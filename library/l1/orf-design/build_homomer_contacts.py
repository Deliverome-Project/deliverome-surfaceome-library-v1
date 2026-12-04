#!/usr/bin/env python3
"""Build per-residue structural homomer interface distances for L1 internal CDSs.

Combines two structural sources with strict experimental precedence:
  1. Primary:   Experimental PDB/cryo-EM biological assemblies (RCSB assembly-1 mmCIFs).
                Identifies every symmetry/ASU copy of the target polymer entity
                (model_num, label_asym_id), maps each copy to the exact ordered CDS
                protein sequence via semi-global pairwise alignment (>=75% identity),
                and computes minimum inter-copy heavy-atom distance via cKDTree.
  2. Secondary: Schweke 2024 AlphaFold-Multimer homo-oligomer models hosted on R2
                (checking complex_pdb_filename with _model_X_rank_Y stripped, falling
                back to dimer_pdb_filename), mapped identically onto the exact CDS.

Precedence rule:
  d_homomer(r) = d_pdb(r) if residue r is resolved in an experimental PDB biological
                 assembly, else d_schweke(r).

Outputs:
  library/l1/orf-design/l1_homomer_contacts.tsv.gz
  library/l1/orf-design/l1_homomer_contacts_summary.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
S5 = REPO / "library/l1/tag-site-benchmarking"
sys.path.insert(0, str(S5))

import d1_snapshot  # noqa: E402

from deliverome_analysis.cloning import library_design as ld  # noqa: E402
from deliverome_analysis.core import s3  # noqa: E402

R2_SCHWEKE_BASE = "https://pub-94415fd52d394bc18219b3957a97b823.r2.dev/schweke"
RCSB_ASM_URL = "https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz"
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL_URL = "https://data.rcsb.org/graphql"

AA3_TO_1 = {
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
    "MSE": "M",
    "SEC": "C",
    "PYL": "K",
    "SEP": "S",
    "TPO": "T",
    "PTR": "Y",
}


def align_chain_to_ref(chain_res_list: list[tuple[str, str]], ref_seq: str) -> dict[str, int]:
    """Map chain residue key -> 1-based ref_seq position via semi-global alignment."""
    if not chain_res_list or not ref_seq:
        return {}
    q_seq = "".join(aa for _, aa in chain_res_list)
    if len(q_seq) < 15:
        return {}
    idx = ref_seq.find(q_seq)
    if idx != -1:
        return {res_id: int(idx + i + 1) for i, (res_id, _) in enumerate(chain_res_list)}
    aln_obj = PairwiseAligner()
    aln_obj.mode = "global"
    aln_obj.match_score = 2.0
    aln_obj.mismatch_score = -2.0
    aln_obj.open_gap_score = -10.0
    aln_obj.extend_gap_score = -0.5
    aln_obj.end_deletion_score = 0.0
    aln_obj.end_insertion_score = 0.0
    aln = aln_obj.align(ref_seq, q_seq)[0]
    t_blocks, q_blocks = aln.aligned
    mapping: dict[str, int] = {}
    matches = 0
    total = 0
    for (ts, te), (qs, _qe) in zip(t_blocks, q_blocks, strict=True):
        for dt in range(te - ts):
            ti = int(ts + dt)
            qi = int(qs + dt)
            total += 1
            if ref_seq[ti] == q_seq[qi]:
                matches += 1
            mapping[chain_res_list[qi][0]] = ti + 1
    if total < 15 or matches / total < 0.75:
        return {}
    return mapping


def parse_mmcif_entity_copies(
    cif_gz_path: Path, target_entity_id: str
) -> dict[tuple[str, str], dict[str, tuple[str, list[tuple[float, float, float]]]]]:
    """Stream heavy atoms of target_entity_id grouped by copy (model_num, label_asym_id)."""
    copies: dict[tuple[str, str], dict[str, tuple[str, list[tuple[float, float, float]]]]] = (
        defaultdict(dict)
    )
    cols: list[str] = []
    in_atom_loop = False
    reading_atoms = False
    idx_group = idx_elem = idx_comp = idx_ent = idx_asym = idx_seq = -1
    idx_ins = idx_x = idx_y = idx_z = idx_model = idx_alt = -1

    with gzip.open(cif_gz_path, "rt", errors="replace") as fh:
        for line in fh:
            if not reading_atoms:
                if line.startswith("_atom_site."):
                    in_atom_loop = True
                    cols.append(line.strip().split(".")[1])
                elif in_atom_loop:
                    col_map = {c: i for i, c in enumerate(cols)}
                    idx_group = col_map.get("group_PDB", -1)
                    idx_elem = col_map.get("type_symbol", -1)
                    idx_comp = col_map.get("label_comp_id", col_map.get("auth_comp_id", -1))
                    idx_ent = col_map.get("label_entity_id", -1)
                    idx_asym = col_map.get("label_asym_id", col_map.get("auth_asym_id", -1))
                    idx_seq = col_map.get("label_seq_id", col_map.get("auth_seq_id", -1))
                    idx_ins = col_map.get("pdbx_PDB_ins_code", -1)
                    idx_x = col_map.get("Cartn_x", -1)
                    idx_y = col_map.get("Cartn_y", -1)
                    idx_z = col_map.get("Cartn_z", -1)
                    idx_model = col_map.get("pdbx_PDB_model_num", -1)
                    idx_alt = col_map.get("label_alt_id", -1)
                    if (
                        min(idx_group, idx_comp, idx_ent, idx_asym, idx_seq, idx_x, idx_y, idx_z)
                        < 0
                    ):
                        return {}
                    reading_atoms = True
                else:
                    continue

            if reading_atoms:
                if line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
                    break
                parts = line.split()
                if len(parts) < len(cols):
                    continue
                if parts[idx_group] != "ATOM" or parts[idx_ent] != target_entity_id:
                    continue
                if idx_elem >= 0 and parts[idx_elem] in ("H", "D"):
                    continue
                if idx_alt >= 0 and parts[idx_alt] not in (".", "?", "A"):
                    continue
                aa1 = AA3_TO_1.get(parts[idx_comp])
                if aa1 is None:
                    continue
                model = parts[idx_model] if idx_model >= 0 else "1"
                asym = parts[idx_asym]
                seq_id = parts[idx_seq]
                ins = parts[idx_ins] if idx_ins >= 0 and parts[idx_ins] not in (".", "?") else ""
                res_key = f"{seq_id}{ins}"
                try:
                    xyz = (float(parts[idx_x]), float(parts[idx_y]), float(parts[idx_z]))
                except ValueError:
                    continue
                cdict = copies[(model, asym)]
                if res_key not in cdict:
                    cdict[res_key] = (aa1, [xyz])
                else:
                    cdict[res_key][1].append(xyz)
    return copies


def parse_pdb_copies(
    pdb_path: Path,
) -> dict[tuple[str, str], dict[str, tuple[str, list[tuple[float, float, float]]]]]:
    """Parse heavy atoms from a Schweke homo-oligomer PDB grouped by (model, chain)."""
    copies: dict[tuple[str, str], dict[str, tuple[str, list[tuple[float, float, float]]]]] = (
        defaultdict(dict)
    )
    model = "1"
    with open(pdb_path, errors="replace") as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec == "MODEL":
                model = line[10:14].strip() or "1"
            elif rec == "ATOM":
                alt = line[16].strip()
                if alt not in ("", "A"):
                    continue
                elem = line[76:78].strip()
                if elem in ("H", "D"):
                    continue
                atom_name = line[12:16].strip()
                if not elem and atom_name.startswith("H"):
                    continue
                aa1 = AA3_TO_1.get(line[17:20].strip())
                if aa1 is None:
                    continue
                chain = line[21].strip() or "A"
                resseq = line[22:27].strip()
                try:
                    xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                except ValueError:
                    continue
                cdict = copies[(model, chain)]
                if resseq not in cdict:
                    cdict[resseq] = (aa1, [xyz])
                else:
                    cdict[resseq][1].append(xyz)
    return copies


def compute_copy_distances(copies: dict, ref_seq: str) -> tuple[dict[int, float], int]:
    """Return ({1-based ref_pos: min_intercopy_heavy_atom_dist_A}, n_mapped_copies)."""
    mapped_copies: list[dict[int, np.ndarray]] = []
    for res_dict in copies.values():
        res_list = [(rk, aa1) for rk, (aa1, _) in res_dict.items()]
        rmap = align_chain_to_ref(res_list, ref_seq)
        if not rmap:
            continue
        pos_coords = {
            pos: np.asarray(res_dict[rk][1], dtype=np.float32) for rk, pos in rmap.items()
        }
        if pos_coords:
            mapped_copies.append(pos_coords)

    n_copies = len(mapped_copies)
    if n_copies < 2:
        return {}, n_copies

    all_pts = [np.vstack(list(mc.values())) for mc in mapped_copies]
    min_dist: dict[int, float] = {}
    for i, mc in enumerate(mapped_copies):
        other_pts = np.vstack([all_pts[j] for j in range(n_copies) if j != i])
        tree = cKDTree(other_pts)
        for pos, coords in mc.items():
            d = float(tree.query(coords, k=1)[0].min())
            if pos not in min_dist or d < min_dist[pos]:
                min_dist[pos] = d
    return min_dist, n_copies


def canonical_schweke_candidates(row: dict) -> list[str]:
    """Return R2 candidate keys (preferring complex_pdb_filename stripped of _model_X_rank_Y)."""
    out: list[str] = []
    for col in ("complex_pdb_filename", "dimer_pdb_filename"):
        raw = row.get(col)
        if raw:
            clean = re.sub(r"_model_\d+_rank_\d+", "", raw)
            out.append(clean)
            if raw != clean:
                out.append(raw)
    return list(dict.fromkeys(out))


def load_cds_sequences(cds_cache: Path) -> dict[str, str]:
    """Load exact ordered CDS amino-acid sequences keyed by protein SHA-256."""
    if not cds_cache.exists():
        s3.processed.download(ld.CDS_KEY, cds_cache)
    raw = json.loads(cds_cache.read_text())
    seq_by_sha: dict[str, str] = {}
    for v in raw.values():
        if isinstance(v, dict) and "cds" in v:
            aa = str(Seq(v["cds"]).translate()).rstrip("*")
            seq_by_sha[hashlib.sha256(aa.encode()).hexdigest()] = aa
    return seq_by_sha


def _compute_pdb_homomers(
    rcsb_index: Path,
    asm_cache: Path,
    acc_to_shas: dict[str, list[tuple[str, str]]],
) -> tuple[dict[str, dict[int, float]], dict[str, str]]:
    """Compute per-residue inter-copy distances from experimental PDB biological assemblies."""
    rcsb = json.loads(rcsb_index.read_text())
    rcsb_by_acc = {info["uniprot_acc"]: info["entries"] for info in rcsb.values()}
    pdb_dists_by_sha: dict[str, dict[int, float]] = {}
    pdb_meta_by_sha: dict[str, str] = {}

    def process_pdb_acc(acc: str):
        entries = rcsb_by_acc.get(acc, [])
        shas = acc_to_shas.get(acc, [])
        if not entries or not shas:
            return []
        parsed_asms = []
        for ent in entries[:3]:
            pdb_id = ent["pdb"].upper()
            ent_id = str(ent["entity_id"])
            cif_path = asm_cache / f"{pdb_id}-assembly1.cif.gz"
            if not cif_path.exists():
                try:
                    resp = requests.get(RCSB_ASM_URL.format(pdb_id=pdb_id), timeout=30)
                    if resp.ok:
                        cif_path.write_bytes(resp.content)
                    else:
                        continue
                except Exception:
                    continue
            try:
                copies = parse_mmcif_entity_copies(cif_path, ent_id)
                if len(copies) >= 2:
                    parsed_asms.append((pdb_id, copies))
            except Exception:
                continue
        results = []
        for sha, ref_seq in shas:
            best_map: dict[int, float] = {}
            used = []
            for pdb_id, copies in parsed_asms:
                dmap, n_cop = compute_copy_distances(copies, ref_seq)
                if dmap and n_cop >= 2:
                    used.append(f"{pdb_id}(n={n_cop})")
                    for pos, d in dmap.items():
                        if pos not in best_map or d < best_map[pos]:
                            best_map[pos] = d
            if best_map:
                results.append((sha, best_map, ";".join(used)))
        return results

    pdb_accs = [acc for acc in acc_to_shas if acc in rcsb_by_acc]
    print(
        f"Computing experimental PDB biological-assembly homomer contacts for {len(pdb_accs)} accessions..."
    )
    with ThreadPoolExecutor(max_workers=8) as ex:
        for res_list in ex.map(process_pdb_acc, pdb_accs):
            for sha, dmap, meta in res_list:
                pdb_dists_by_sha[sha] = dmap
                pdb_meta_by_sha[sha] = meta
    print(f"  PDB homomers mapped: {len(pdb_dists_by_sha)} CDSs")
    return pdb_dists_by_sha, pdb_meta_by_sha


def _compute_schweke_homomers(
    schweke_cache: Path,
    acc_to_shas: dict[str, list[tuple[str, str]]],
) -> tuple[dict[str, dict[int, float]], dict[str, str]]:
    """Compute per-residue inter-copy distances from Schweke 2024 homo-oligomer models."""
    sch_rows = d1_snapshot.query(
        "SELECT uniprot_acc, gene_symbol, stoichiometry, has_higher_order_complex, "
        "dimer_pdb_filename, complex_pdb_filename FROM schweke_homomer_public"
    )
    sch_by_acc: dict[str, dict] = {}
    for r in sch_rows:
        acc = r["uniprot_acc"]
        if acc in acc_to_shas and (r.get("complex_pdb_filename") or r.get("dimer_pdb_filename")):
            prev = sch_by_acc.get(acc)
            if prev is None or (r.get("stoichiometry") or 0) > (prev.get("stoichiometry") or 0):
                sch_by_acc[acc] = r

    sch_dists_by_sha: dict[str, dict[int, float]] = {}
    sch_meta_by_sha: dict[str, str] = {}

    def process_sch_acc(acc: str):
        row = sch_by_acc[acc]
        shas = acc_to_shas[acc]
        candidates = canonical_schweke_candidates(row)
        local_path = None
        used_fn = None
        for fn in candidates:
            p = schweke_cache / fn
            if p.exists() and p.stat().st_size > 500:
                local_path = p
                used_fn = fn
                break
        if local_path is None:
            for fn in candidates:
                try:
                    resp = requests.get(f"{R2_SCHWEKE_BASE}/{fn}", timeout=10)
                    if resp.ok and len(resp.content) > 500:
                        p = schweke_cache / fn
                        p.write_bytes(resp.content)
                        local_path = p
                        used_fn = fn
                        break
                except Exception:
                    continue
        if local_path is None:
            return []
        copies = parse_pdb_copies(local_path)
        results = []
        for sha, ref_seq in shas:
            dmap, n_cop = compute_copy_distances(copies, ref_seq)
            if dmap and n_cop >= 2:
                results.append((sha, dmap, f"{used_fn}(n={n_cop})"))
        return results

    print(f"Computing Schweke 2024 homomer contacts for {len(sch_by_acc)} accessions...")
    with ThreadPoolExecutor(max_workers=8) as ex:
        for res_list in ex.map(process_sch_acc, list(sch_by_acc.keys())):
            for sha, dmap, meta in res_list:
                sch_dists_by_sha[sha] = dmap
                sch_meta_by_sha[sha] = meta
    print(f"  Schweke homomers mapped: {len(sch_dists_by_sha)} CDSs")
    return sch_dists_by_sha, sch_meta_by_sha


def _write_homomer_table(
    out_tsv: Path,
    targets: pd.DataFrame,
    pdb_dists_by_sha: dict[str, dict[int, float]],
    pdb_meta_by_sha: dict[str, str],
    sch_dists_by_sha: dict[str, dict[int, float]],
    sch_meta_by_sha: dict[str, str],
) -> dict:
    """Write compressed per-residue homomer table with strict PDB-primary precedence."""
    sha_to_info = {
        r.sequence_sha256: (str(r.uniprot_acc), str(r.gene))
        for r in targets.itertuples(index=False)
    }
    all_shas = sorted(set(pdb_dists_by_sha) | set(sch_dists_by_sha))
    n_rows = 0
    n_pdb_res = 0
    n_sch_res = 0
    with gzip.open(out_tsv, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "sequence_sha256",
                "uniprot_acc",
                "gene",
                "residue",
                "d_homomer",
                "d_pdb",
                "d_schweke",
                "primary_source",
                "pdb_assemblies",
                "schweke_model",
            ]
        )
        for sha in all_shas:
            acc, gene = sha_to_info[sha]
            pm = pdb_dists_by_sha.get(sha, {})
            sm = sch_dists_by_sha.get(sha, {})
            p_meta = pdb_meta_by_sha.get(sha, "")
            s_meta = sch_meta_by_sha.get(sha, "")
            for pos in sorted(set(pm) | set(sm)):
                dp = pm.get(pos)
                ds = sm.get(pos)
                if dp is not None:
                    d_hom, src = dp, "pdb_assembly"
                    n_pdb_res += 1
                else:
                    d_hom, src = ds, "schweke_2024"
                    n_sch_res += 1
                w.writerow(
                    [
                        sha,
                        acc,
                        gene,
                        pos,
                        f"{d_hom:.2f}",
                        f"{dp:.2f}" if dp is not None else "",
                        f"{ds:.2f}" if ds is not None else "",
                        src,
                        p_meta,
                        s_meta,
                    ]
                )
                n_rows += 1
    n_eval = int(targets["sequence_sha256"].nunique())
    return {
        "precedence_rule": "d_homomer = d_pdb if resolved in experimental PDB biological assembly else d_schweke",
        "n_internal_cdss_evaluated": n_eval,
        "n_cdss_with_pdb_assembly": len(pdb_dists_by_sha),
        "n_cdss_with_schweke_model": len(sch_dists_by_sha),
        "n_cdss_union": len(all_shas),
        "pct_internal_cdss_covered": round(100.0 * len(all_shas) / max(1, n_eval), 1),
        "n_residue_rows": n_rows,
        "n_residues_from_pdb_assembly": n_pdb_res,
        "n_residues_from_schweke_2024": n_sch_res,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rcsb-index", type=Path, default=Path("/tmp/rcsb_internal_homomers.json"))
    ap.add_argument("--asm-cache", type=Path, default=Path("/tmp/rcsb_asm_cache"))
    ap.add_argument("--schweke-cache", type=Path, default=Path("/tmp/schweke_cache"))
    ap.add_argument("--cds-cache", type=Path, default=Path("/tmp/cds_cache.json"))
    ap.add_argument("--out-tsv", type=Path, default=HERE / "l1_homomer_contacts.tsv.gz")
    ap.add_argument("--out-summary", type=Path, default=HERE / "l1_homomer_contacts_summary.json")
    args = ap.parse_args()

    args.asm_cache.mkdir(parents=True, exist_ok=True)
    args.schweke_cache.mkdir(parents=True, exist_ok=True)

    arm_df = pd.read_csv(S5 / "l1_internal_arm_decisions.tsv", sep="\t", low_memory=False)
    built = arm_df[arm_df["decision"] == "build"].copy()
    manifest = pd.read_csv(HERE / "library_manifest_l1.tsv", sep="\t", low_memory=False)
    adopted = pd.read_csv(S5 / "l1_adopted_targets.tsv", sep="\t", low_memory=False)
    cid_to_acc = dict(zip(manifest["candidate_id"], manifest["structure_acc"], strict=False))
    sha_to_acc = dict(zip(adopted["sequence_sha256"], adopted["uniprot_acc"], strict=False))
    built["uniprot_acc"] = (
        built["sequence_sha256"].map(sha_to_acc).fillna(built["design_id"].map(cid_to_acc))
    )

    seq_by_sha = load_cds_sequences(args.cds_cache)
    seq_cache_acc = json.loads((S5 / "sequences_cache.json").read_text())
    if Path("/tmp/uniprot_seq_cache.json").exists():
        seq_cache_acc.update(json.loads(Path("/tmp/uniprot_seq_cache.json").read_text()))

    targets = (
        built[["sequence_sha256", "uniprot_acc", "gene", "design_id"]]
        .drop_duplicates("sequence_sha256")
        .copy()
    )
    acc_to_shas: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for r in targets.itertuples(index=False):
        ref_seq = seq_by_sha.get(r.sequence_sha256) or seq_cache_acc.get(str(r.uniprot_acc), "")
        if ref_seq and pd.notna(r.uniprot_acc):
            acc_to_shas[str(r.uniprot_acc)].append((r.sequence_sha256, ref_seq))

    pdb_dists, pdb_meta = _compute_pdb_homomers(args.rcsb_index, args.asm_cache, acc_to_shas)
    sch_dists, sch_meta = _compute_schweke_homomers(args.schweke_cache, acc_to_shas)
    summary = _write_homomer_table(args.out_tsv, targets, pdb_dists, pdb_meta, sch_dists, sch_meta)
    args.out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
