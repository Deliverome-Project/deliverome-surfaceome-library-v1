"""Compute pre-registered continuous ColabFold refold & steric-clash covariates for all 3,352 L1 constructs.

Reads the frozen order of record (`l1_order_plan.tsv`, `synthesis_compliance.tsv`,
`l1_order_inserts_recoded.fasta`), joins ColabFold refold metadata (`tag_refold_structures.tsv`,
`tag_refold_metrics.tsv`, `tag_refold_verdicts.tsv`), and computes exact `< 2.5 A` heavy-atom
cassette-native steric clashes (`clash_pairs_2p5A`, `clash_cassette_res_2p5A`) from each
construct's tagged PDB (using local cache first, falling back to `s3.processed.download`).

Writes `l1_order_refold_covariates.tsv` (3,352 rows, plate-ordered) and classifies each construct
into an interpretable three-tier `refold_risk_tier`:
  - `clash_or_burial_risk`: `clash_pairs_2p5A >= 5`, `cassette_contact_res >= 20`, or mechanistic
    refold flag (epitope RSA < 0.25, >= 5 confident epitope contacts, confident cassette helix,
    or lost native TM1 helix).
  - `afdb_drift_only`: legacy binary `fail` triggered solely by AFDB lDDT drift (< 0.85 global or
    < 0.70 site) with < 5 steric clashes, < 20 cassette contacts, and zero mechanistic flags.
  - `clean`: passes mechanistic, clash, and lDDT checks.

Usage:
    uv run --locked python compute_l1_order_refold_covariates.py
    uv run --locked python compute_l1_order_refold_covariates.py --report-only
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

RP = Path(__file__).resolve().parent
S4E9 = RP.parent
sys.path.insert(0, str(S4E9))

from refold_check_clash_validation import CLASH_CUTOFF_A, _heavy_atoms_by_residue  # noqa: E402

from deliverome_analysis.cloning import library_design as ld  # noqa: E402
from deliverome_analysis.cloning import plasmid_qc as qc  # noqa: E402
from deliverome_analysis.core import s3  # noqa: E402
from deliverome_analysis.surfaceome import topology  # noqa: E402

DEFAULT_OUT = RP / "l1_order_refold_covariates.tsv"
TAGGED_FOLDS_CACHE = Path.home() / ".cache" / "deliverome-analysis" / "tagged-folds"
IGK_LEADER = "METDTLLLWVLLLWVPGSTG"
SPYTAG003_SEQ = "RGVPHIVMVDAYKRYK"
ALFA_SEQ = "SRLEEELRRRLTE"
HALF_BILAYER_A = 15.0  # canonical 30 A hydrophobic membrane core half-thickness
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

COLUMNS = [
    "insert_id",
    "arm_id",
    "design_id",
    "gene_symbol",
    "rung",
    "fold_id",
    "tagged_sha256",
    "native_ref_kind",
    "native_aa",
    "lddt_confident",
    "lddt_site",
    "spytag003_rsa",
    "alfa_rsa",
    "min_epitope_rsa",
    "cassette_contact_res",
    "epitope_confident_contact_res",
    "clash_pairs_2p5A",
    "clash_cassette_res_2p5A",
    "spytag003_min_dist_to_tm_A",
    "alfa_min_dist_to_tm_A",
    "spytag003_z_above_bilayer_A",
    "alfa_z_above_bilayer_A",
    "legacy_verdict",
    "legacy_verdict_reasons",
    "refold_risk_tier",
]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_fasta_by_arm(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def _clashes_span(
    pdb_path: Path, c0: int, c1: int, cutoff: float = CLASH_CUTOFF_A
) -> tuple[int, int]:
    """Count heavy-atom `< cutoff` residue pairs and clashing cassette residues on `[c0, c1)`."""
    res_atoms = _heavy_atoms_by_residue(pdb_path)
    cas_indices = range(c0, min(c1, len(res_atoms)))
    nat_indices = [
        i for i in range(len(res_atoms)) if (i < c0 - 1 or i > c1) and len(res_atoms[i]) > 0
    ]
    if not nat_indices:
        return 0, 0
    nat_coords = np.vstack([res_atoms[i] for i in nat_indices])
    nat_owner = np.concatenate([np.full(len(res_atoms[i]), i, dtype=int) for i in nat_indices])
    cutoff2 = cutoff * cutoff
    total_pairs = 0
    clashing_cas = 0
    for ci in cas_indices:
        ca = res_atoms[ci]
        if len(ca) == 0:
            continue
        diff = ca[:, None, :] - nat_coords[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", diff, diff)
        hit = np.unique(nat_owner[np.any(d2 < cutoff2, axis=0)])
        if len(hit):
            total_pairs += len(hit)
            clashing_cas += 1
    return total_pairs, clashing_cas


def _parse_pdb_seq_and_ca(pdb_path: Path) -> tuple[str, np.ndarray]:
    """Return (one-letter sequence, CA coords (N, 3)) ordered identically to _heavy_atoms_by_residue."""
    seq: list[str] = []
    ca: list[tuple[float, float, float]] = []
    seen: set[tuple[str, str]] = set()
    with pdb_path.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM  ") or line[12:16].strip() != "CA":
                continue
            key = (line[21], line[22:27])
            if key in seen:
                continue
            seen.add(key)
            seq.append(THREE_TO_ONE.get(line[17:20].strip(), "X"))
            ca.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return "".join(seq), (np.array(ca, dtype=float) if ca else np.zeros((0, 3), dtype=float))


def _min_heavy_dist(
    res_atoms: list[np.ndarray], group_a: range, group_b: list[int]
) -> float | None:
    a_chunks = [res_atoms[i] for i in group_a if i < len(res_atoms) and len(res_atoms[i]) > 0]
    b_chunks = [res_atoms[i] for i in group_b if i < len(res_atoms) and len(res_atoms[i]) > 0]
    if not a_chunks or not b_chunks:
        return None
    a_coords = np.vstack(a_chunks)
    b_coords = np.vstack(b_chunks)
    diff = a_coords[:, None, :] - b_coords[None, :, :]
    d2 = np.einsum("ijk,ijk->ij", diff, diff)
    return float(np.sqrt(np.min(d2)))


def _tm_geometry(
    pdb_path: Path,
    res_atoms: list[np.ndarray],
    c0: int,
    c1: int,
    native_seq: str,
    native_topo: str,
) -> tuple[float | None, float | None, float | None, float | None]:
    """Compute (spy_min_tm_A, alfa_min_tm_A, spy_z_bilayer_A, alfa_z_bilayer_A)."""
    if not native_seq or not native_topo or "M" not in native_topo:
        return None, None, None, None
    pdb_seq, ca = _parse_pdb_seq_and_ca(pdb_path)
    if len(pdb_seq) != len(res_atoms) or len(ca) != len(res_atoms):
        return None, None, None, None
    cas_seq = pdb_seq[c0:c1]
    spy_off = cas_seq.find(SPYTAG003_SEQ)
    alfa_off = cas_seq.find(ALFA_SEQ)
    spy_rng = range(c0 + spy_off, c0 + spy_off + len(SPYTAG003_SEQ)) if spy_off >= 0 else None
    alfa_rng = range(c0 + alfa_off, c0 + alfa_off + len(ALFA_SEQ)) if alfa_off >= 0 else None

    # Map every DeepTMHMM v1 native TM ('M') helix onto PDB residue indices outside [c0, c1).
    pre_seq = pdb_seq[:c0]
    suf_seq = pdb_seq[c1:]
    tm_indices: list[int] = []
    helix_vecs: list[np.ndarray] = []
    for m in re.finditer(r"M+", native_topo):
        m0, m1 = m.start(), m.end()
        if m1 - m0 < 5:
            continue
        sub = native_seq[m0:m1]
        p0 = -1
        hit_pre = pre_seq.find(sub)
        hit_suf = suf_seq.find(sub)
        if hit_pre >= 0 and hit_suf < 0:
            p0 = hit_pre
        elif hit_suf >= 0 and hit_pre < 0:
            p0 = c1 + hit_suf
        elif hit_pre >= 0 and hit_suf >= 0:
            # Disambiguate rare duplicate TM sequence by proximity to expected offset
            p0 = (
                hit_pre
                if abs(hit_pre - m0) <= abs((c1 + hit_suf) - (m0 + (c1 - c0)))
                else (c1 + hit_suf)
            )
        if p0 < 0:
            continue
        p1 = p0 + (m1 - m0)
        tm_indices.extend(range(p0, p1))
        # Determine I -> O helix direction from flanking DeepTMHMM v1 labels
        left_ch = native_topo[m0 - 1] if m0 > 0 else ""
        right_ch = native_topo[m1] if m1 < len(native_topo) else ""
        k = min(4, (p1 - p0) // 2)
        if k >= 1:
            n_end = ca[p0 : p0 + k].mean(axis=0)
            c_end = ca[p1 - k : p1].mean(axis=0)
            if left_ch == "I" or right_ch == "O":
                v = c_end - n_end  # I -> O
            elif left_ch in ("O", "S") or right_ch == "I":
                v = n_end - c_end  # O -> I reversed to I -> O
            else:
                v = None
            if v is not None:
                norm = float(np.linalg.norm(v))
                if norm > 1e-3:
                    helix_vecs.append(v / norm)

    if not tm_indices:
        return None, None, None, None
    spy_d = _min_heavy_dist(res_atoms, spy_rng, tm_indices) if spy_rng is not None else None
    alfa_d = _min_heavy_dist(res_atoms, alfa_rng, tm_indices) if alfa_rng is not None else None

    spy_z: float | None = None
    alfa_z: float | None = None
    if helix_vecs:
        n_vec = np.sum(helix_vecs, axis=0)
        norm = float(np.linalg.norm(n_vec))
        if norm > 1e-3:
            n_hat = n_vec / norm
            z_mid = float(np.median(ca[tm_indices] @ n_hat))
            z_outer = z_mid + HALF_BILAYER_A
            if spy_rng is not None:
                spy_z = float(np.mean(ca[list(spy_rng)] @ n_hat) - z_outer)
            if alfa_rng is not None:
                alfa_z = float(np.mean(ca[list(alfa_rng)] @ n_hat) - z_outer)
    return spy_d, alfa_d, spy_z, alfa_z


def _work_clash(
    task: tuple[int, str, int, int, str, str],
) -> tuple[int, int, int, float | None, float | None, float | None, float | None]:
    idx, path_str, c0, c1, native_seq, native_topo = task
    pdb_path = Path(path_str)
    res_atoms = _heavy_atoms_by_residue(pdb_path)
    cas_indices = range(c0, min(c1, len(res_atoms)))
    nat_indices = [
        i for i in range(len(res_atoms)) if (i < c0 - 1 or i > c1) and len(res_atoms[i]) > 0
    ]
    total_pairs = 0
    clashing_cas = 0
    if nat_indices:
        nat_coords = np.vstack([res_atoms[i] for i in nat_indices])
        nat_owner = np.concatenate([np.full(len(res_atoms[i]), i, dtype=int) for i in nat_indices])
        cutoff2 = CLASH_CUTOFF_A * CLASH_CUTOFF_A
        for ci in cas_indices:
            ca_atoms = res_atoms[ci]
            if len(ca_atoms) == 0:
                continue
            diff = ca_atoms[:, None, :] - nat_coords[None, :, :]
            d2 = np.einsum("ijk,ijk->ij", diff, diff)
            hit = np.unique(nat_owner[np.any(d2 < cutoff2, axis=0)])
            if len(hit):
                total_pairs += len(hit)
                clashing_cas += 1
    spy_d, alfa_d, spy_z, alfa_z = _tm_geometry(
        pdb_path, res_atoms, c0, c1, native_seq, native_topo
    )
    return idx, total_pairs, clashing_cas, spy_d, alfa_d, spy_z, alfa_z


def _native_ref_kind(native_model: str) -> str:
    if native_model.startswith("AFDB"):
        return "afdb"
    if "own untagged" in native_model:
        return "own_untagged"
    if native_model.startswith("processed://"):
        return "s3_colabfold"
    return "afdb" if not native_model else "other"


def _classify_risk_tier(
    verdict: str, reasons: str, clashes: int, ccr: int | None, min_rsa: float | None
) -> str:
    has_mech = any(k in reasons for k in ("buried", "epitope residues", "helix", "TM1"))
    if (
        clashes >= 5
        or (ccr is not None and ccr >= 20)
        or has_mech
        or (min_rsa is not None and min_rsa < 0.25)
    ):
        return "clash_or_burial_risk"
    if verdict == "fail":
        return "afdb_drift_only"
    return "clean"


def _resolve_pdb(fold_id: str, pdb_key: str, local_by_fid: dict[str, Path]) -> Path:
    if fold_id in local_by_fid:
        return local_by_fid[fold_id]
    key = pdb_key.removeprefix("processed://")
    return Path(s3.processed.download(key))


def _load_indexes() -> tuple[
    dict[str, Path], dict[str, dict[str, str]], dict[str, dict[str, str]], dict[str, dict[str, str]]
]:
    local_by_fid: dict[str, Path] = {}
    if TAGGED_FOLDS_CACHE.exists():
        for p in TAGGED_FOLDS_CACHE.rglob("*.pdb"):
            if p.parent.name != "refold-validation-2026-11-20":
                local_by_fid[p.stem] = p

    struct_by_sha: dict[str, dict[str, str]] = {}
    for row in _read_tsv(S4E9 / "tag_refold_structures.tsv"):
        if row.get("kind") != "tagged":
            continue
        sha = row["tagged_sha256"]
        if sha not in struct_by_sha or (
            row["fold_id"] in local_by_fid and struct_by_sha[sha]["fold_id"] not in local_by_fid
        ):
            struct_by_sha[sha] = row

    metric_by_sha: dict[str, dict[str, str]] = {}
    for row in _read_tsv(S4E9 / "tag_refold_metrics.tsv"):
        if row.get("verdict") not in ("pass", "fail"):
            continue
        sha = row["tagged_sha256"]
        if sha not in metric_by_sha or (
            row["fold_id"] in local_by_fid and metric_by_sha[sha]["fold_id"] not in local_by_fid
        ):
            metric_by_sha[sha] = row

    verdict_by_sha = {
        r["tagged_sha256"]: r
        for r in _read_tsv(S4E9 / "tag_refold_verdicts.tsv")
        if r.get("verdict") in ("pass", "fail")
    }
    return local_by_fid, struct_by_sha, metric_by_sha, verdict_by_sha


def compute_rows(workers: int = 8) -> list[dict[str, str]]:
    summary = json.loads((S4E9 / "synthesis_compliance_summary.json").read_text(encoding="utf-8"))
    fasta_key = summary["recoded_fasta"].removeprefix("processed://")
    fasta = _read_fasta_by_arm(Path(s3.processed.download(fasta_key)))
    plan = _read_tsv(RP / "l1_order_plan.tsv")
    synth = {r["arm_id"]: r for r in _read_tsv(S4E9 / "synthesis_compliance.tsv")}
    local_by_fid, struct_by_sha, metric_by_sha, verdict_by_sha = _load_indexes()
    manifest_rows = [
        r for r in _read_tsv(S4E9 / "candidate_manifest_tranches.tsv") if ld.is_active(r)
    ]
    cid_by_did = {r["design_id"]: r["candidate_id"] for r in manifest_rows}
    native_prots = ld.designed_proteins(
        S4E9 / "candidate_manifest_tranches.tsv", library=ld.LIBRARY_L1
    )
    topo_by_did: dict[str, tuple[str, str]] = {}
    for did, cid in cid_by_did.items():
        if cid in native_prots:
            nseq = native_prots[cid]["sequence"]
            trec = topology.for_sequence(nseq) or {}
            topo_by_did[did] = (nseq, str(trec.get("per_residue_topology") or ""))

    staged: list[tuple[dict[str, str], dict[str, str], dict[str, str], dict[str, str], str]] = []
    tasks: list[tuple[int, str, int, int, str, str]] = []
    for idx, prow in enumerate(plan):
        arm_id = prow["arm_id"]
        prot = qc.translate_insert(fasta[arm_id])
        sha = hashlib.sha256(prot.encode("ascii")).hexdigest()
        sha_mat = (
            hashlib.sha256(prot[len(IGK_LEADER) :].encode("ascii")).hexdigest()
            if prot.startswith(IGK_LEADER)
            else ""
        )
        srow = struct_by_sha.get(sha) or (struct_by_sha.get(sha_mat) if sha_mat else None)
        if srow is None:
            raise ValueError(
                f"{arm_id} ({prow['design_id']}): missing row in tag_refold_structures.tsv"
            )
        use_sha = srow["tagged_sha256"]
        mrow = metric_by_sha.get(use_sha) or verdict_by_sha.get(use_sha) or {}
        pdb_path = _resolve_pdb(srow["fold_id"], srow["pdb_key"], local_by_fid)
        c0 = int(srow["cassette_start_1based"]) - 1
        c1 = int(srow["cassette_end_1based"])
        nseq, ntopo = topo_by_did.get(prow["design_id"], ("", ""))
        staged.append((prow, synth[arm_id], srow, mrow, use_sha))
        tasks.append((idx, str(pdb_path), c0, c1, nseq, ntopo))

    with ProcessPoolExecutor(max_workers=workers) as ex:
        geom_by_idx = {
            idx: (p, c, sd, ad, sz, az)
            for idx, p, c, sd, ad, sz, az in ex.map(_work_clash, tasks, chunksize=32)
        }

    out: list[dict[str, str]] = []
    for idx, (prow, syn, srow, mrow, use_sha) in enumerate(staged):
        clashes, clash_cas, spy_d, alfa_d, spy_z, alfa_z = geom_by_idx[idx]
        spy_s = mrow.get("spytag003_rsa", "")
        alfa_s = mrow.get("alfa_rsa", "")
        min_rsa_f: float | None = min(float(spy_s), float(alfa_s)) if spy_s and alfa_s else None
        ccr_s = mrow.get("cassette_contact_res", "")
        ccr_i = int(float(ccr_s)) if ccr_s else None
        verdict = mrow.get("verdict") or srow.get("verdict", "")
        reasons = mrow.get("verdict_reasons", "")
        tier = _classify_risk_tier(verdict, reasons, clashes, ccr_i, min_rsa_f)
        out.append(
            {
                "insert_id": prow["insert_id"],
                "arm_id": prow["arm_id"],
                "design_id": prow["design_id"],
                "gene_symbol": syn["gene_symbol"],
                "rung": prow["rung"],
                "fold_id": srow["fold_id"],
                "tagged_sha256": use_sha,
                "native_ref_kind": _native_ref_kind(mrow.get("native_model", "")),
                "native_aa": mrow.get("native_aa", ""),
                "lddt_confident": mrow.get("lddt_confident", ""),
                "lddt_site": mrow.get("lddt_site", ""),
                "spytag003_rsa": spy_s,
                "alfa_rsa": alfa_s,
                "min_epitope_rsa": f"{min_rsa_f:.3f}" if min_rsa_f is not None else "",
                "cassette_contact_res": str(ccr_i) if ccr_i is not None else "",
                "epitope_confident_contact_res": mrow.get("epitope_confident_contact_res", ""),
                "clash_pairs_2p5A": str(clashes),
                "clash_cassette_res_2p5A": str(clash_cas),
                "spytag003_min_dist_to_tm_A": f"{spy_d:.2f}" if spy_d is not None else "",
                "alfa_min_dist_to_tm_A": f"{alfa_d:.2f}" if alfa_d is not None else "",
                "spytag003_z_above_bilayer_A": f"{spy_z:.2f}" if spy_z is not None else "",
                "alfa_z_above_bilayer_A": f"{alfa_z:.2f}" if alfa_z is not None else "",
                "legacy_verdict": verdict,
                "legacy_verdict_reasons": reasons,
                "refold_risk_tier": tier,
            }
        )
    return out


def summarize(rows: list[dict[str, str]]) -> None:
    tiers = Counter(r["refold_risk_tier"] for r in rows)
    ge5 = sum(int(r["clash_pairs_2p5A"]) >= 5 for r in rows)
    ge8 = sum(int(r["clash_pairs_2p5A"]) >= 8 for r in rows)
    print(f"Total constructs: {len(rows)}")
    print(f"Risk tiers: {dict(tiers)}")
    print(
        f"Steric clashes (<2.5 A): >=5: {ge5} ({ge5 / len(rows):.1%}), >=8: {ge8} ({ge8 / len(rows):.1%})"
    )
    for rung in sorted({r["rung"] for r in rows}):
        sub = [r for r in rows if r["rung"] == rung]
        rt = Counter(r["refold_risk_tier"] for r in sub)
        c5 = sum(int(r["clash_pairs_2p5A"]) >= 5 for r in sub)
        print(
            f"  {rung:10s} (n={len(sub):4d}): clean={rt['clean']:4d} afdb_drift={rt['afdb_drift_only']:3d} clash/burial={rt['clash_or_burial_risk']:3d} (clashes>=5: {c5:3d})"
        )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--report-only", action="store_true", help="summarize committed TSV offline")
    args = ap.parse_args()

    if args.report_only:
        summarize(_read_tsv(args.out))
        return 0

    rows = compute_rows(workers=args.workers)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out} ({len(rows)} rows)")
    summarize(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
