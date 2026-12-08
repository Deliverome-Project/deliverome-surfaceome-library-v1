#!/usr/bin/env python3
"""Generate a 20-variant high-frequency human codon palette for SpyTag003 and P-ALFA-P and assign
an orthogonal, full-context-verified ``(spytag_id, alfa_id)`` pair to every ordered L1 arm.

Replaces the single shared p003 DNA sequence in SpyTag003 (48 nt) and P-ALFA-P (45 nt) with a
limited 20-variant high-frequency human codon palette (seeded with p003 as variant 01) while
preserving each construct's per-arm diversified ``GGGGS`` linkers. Every assignment is checked in
the arm's full flanking context (upstream ORF/Igk + diversified GGGGS + SpyTag + (GGGGS)2 + ALFA +
GGGGS + downstream ORF/TAA+T7) for Type IIS sites, splice donors, poly(A)/RBP motifs, homopolymers,
Tn5 mosaic-end similarity, 50-bp GC, and ViennaRNA local mRNA folding.

    uv run --locked python assign_l1_tag_palette.py           # build & write tables
    uv run --locked python assign_l1_tag_palette.py --check   # verify committed tables reproduce
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import l1_arm_ids as arm_ids  # noqa: E402
import synthesis_compliance as sc  # noqa: E402

from deliverome_analysis.cloning import plasmid_qc as qc  # noqa: E402
from deliverome_analysis.cloning import seqtools  # noqa: E402

OUT_PALETTE = HERE / "l1_tag_palette.tsv"
OUT_ASSIGN = HERE / "l1_tag_palette_assignments.tsv"
PLAN_TSV = HERE / "reviewer-package" / "l1_order_plan.tsv"

N_VARIANTS = 20
SEED = 2026_12_08

SPYTAG_AA = "RGVPHIVMVDAYKRYK"
ALFA_AA = "PSRLEEELRRRLTEP"
P003_SPYTAG_NT = qc.P003_CASSETTE_NT[15:63]
P003_ALFA_NT = qc.P003_CASSETTE_NT[93:138]
SPYTAG_SLICE = slice(15, 63)
ALFA_SLICE = slice(93, 138)

#: High-frequency human codons (relative usage >= 15% per amino acid; excludes rare/CpG codons
#: CGA, CGT, ATA, CTA, TTA, GTA, TCG, CCG, ACG, GCG).
HUMAN_HIGH_FREQ: dict[str, tuple[str, ...]] = {
    "A": ("GCC", "GCT", "GCA"),
    "D": ("GAC", "GAT"),
    "E": ("GAG", "GAA"),
    "G": ("GGC", "GGG", "GGA", "GGT"),
    "H": ("CAC", "CAT"),
    "I": ("ATC", "ATT"),
    "K": ("AAG", "AAA"),
    "L": ("CTG", "CTC", "TTG", "CTT"),
    "M": ("ATG",),
    "P": ("CCC", "CCT", "CCA"),
    "R": ("CGG", "CGC", "AGG", "AGA"),
    "S": ("AGC", "TCC", "TCT", "AGT", "TCA"),
    "T": ("ACC", "ACA", "ACT"),
    "V": ("GTG", "GTC", "GTT"),
    "Y": ("TAC", "TAT"),
}

#: Relative human codon usage weights (Kazusa / CoCoPUTs) for CAI reporting.
HUMAN_CODON_WEIGHT: dict[str, float] = {
    "GCC": 1.00,
    "GCT": 0.67,
    "GCA": 0.58,
    "GCG": 0.27,
    "GAC": 1.00,
    "GAT": 0.85,
    "GAG": 1.00,
    "GAA": 0.72,
    "GGC": 1.00,
    "GGG": 0.74,
    "GGA": 0.74,
    "GGT": 0.47,
    "CAC": 1.00,
    "CAT": 0.72,
    "ATC": 1.00,
    "ATT": 0.77,
    "ATA": 0.36,
    "AAG": 1.00,
    "AAA": 0.75,
    "CTG": 1.00,
    "CTC": 0.49,
    "TTG": 0.33,
    "CTT": 0.33,
    "CTA": 0.18,
    "TTA": 0.19,
    "ATG": 1.00,
    "CCC": 1.00,
    "CCT": 0.88,
    "CCA": 0.85,
    "CCG": 0.34,
    "CGG": 1.00,
    "CGC": 0.90,
    "AGG": 1.00,
    "AGA": 1.00,
    "CGA": 0.52,
    "CGT": 0.38,
    "AGC": 1.00,
    "TCC": 0.92,
    "TCT": 0.79,
    "AGT": 0.63,
    "TCA": 0.63,
    "TCG": 0.21,
    "ACC": 1.00,
    "ACA": 0.78,
    "ACT": 0.69,
    "ACG": 0.31,
    "GTG": 1.00,
    "GTC": 0.52,
    "GTT": 0.39,
    "GTA": 0.26,
    "TAC": 1.00,
    "TAT": 0.79,
}

EXTRA_TYPE_IIS = ("CACCTGC", "GCAGGTG", "GCTCTTC", "GAAGAGC", "GCGATG", "CATCGC")
CORE_TYPE_IIS = ("GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GAAGAC", "GTCTTC")
ALL_TYPE_IIS = CORE_TYPE_IIS + EXTRA_TYPE_IIS
DONOR_RE = re.compile(r"GT[AG]AGT")
RBP_RE = re.compile(r"AATAAA|ATTAAA|ATTTA|TGTA[ACT]ATA")
HOMOPOLY4_RE = re.compile(r"A{4}|T{4}|C{4}|G{4}")
HOMOPOLY5_RE = re.compile(r"A{5}|T{5}|C{5}|G{5}")

DECIDED_BY = (
    "Becca Carlson, 2026-12-08 (20-variant high-frequency human tag palette for SpyTag003 and "
    "P-ALFA-P; cuts modeled tag swapping ~20x while keeping validated human codons)"
)
IMPLEMENTED_BY = "Antigravity session, 2026-12-08 (assign_l1_tag_palette.py)"

PALETTE_COLS = [
    "tag",
    "variant_id",
    "tag_aa",
    "tag_nt",
    "is_p003_seed",
    "gc",
    "human_cai",
    "tag_mfe_kcal",
    "max_shared_kmer_nt",
    "decided_by",
    "implemented_by",
]
ASSIGN_COLS = [
    "arm_id",
    "design_id",
    "gene_symbol",
    "rung",
    "spytag_id",
    "alfa_id",
    "spytag_nt",
    "alfa_nt",
    "cassette_mfe_before",
    "cassette_mfe_after",
    "decided_by",
    "implemented_by",
]


def _cai(dna: str) -> float:
    import math

    codons = [dna[i : i + 3] for i in range(0, len(dna), 3)]
    return round(math.exp(sum(math.log(HUMAN_CODON_WEIGHT[c]) for c in codons) / len(codons)), 4)


def _gc(dna: str) -> float:
    return round((dna.count("G") + dna.count("C")) / len(dna), 4)


def _mfe(dna: str) -> float:
    import RNA

    _, mfe = RNA.fold(dna.replace("T", "U"))
    return round(float(mfe), 2)


def _max_shared_substr(a: str, b: str) -> int:
    best = 0
    la, lb = len(a), len(b)
    for i in range(la):
        for j in range(lb):
            k = 0
            while i + k < la and j + k < lb and a[i + k] == b[j + k]:
                k += 1
            if k > best:
                best = k
    return best


def generate_tag_palette(
    tag_name: str, aa: str, p003_seed: str, max_kmer: int, seed_offset: int
) -> list[dict[str, str]]:
    """Deterministically build 20 high-frequency human encodings seeded with p003."""
    assert seqtools.translate(p003_seed) == aa, f"{tag_name} seed translation mismatch"
    rng = random.Random(SEED + seed_offset)
    p003_mfe = _mfe(p003_seed)
    chosen = [p003_seed]
    k = max_kmer + 1
    seen_kmers = {p003_seed[i : i + k] for i in range(len(p003_seed) - k + 1)}
    prefix = "spy" if tag_name == "SpyTag003" else "alfa"

    for _ in range(250_000):
        if len(chosen) >= N_VARIANTS:
            break
        seq = "".join(rng.choice(HUMAN_HIGH_FREQ[r]) for r in aa)
        gc_v = _gc(seq)
        if not (0.45 <= gc_v <= 0.65):
            continue
        if HOMOPOLY4_RE.search(seq) or DONOR_RE.search(seq) or RBP_RE.search(seq):
            continue
        if any(p in seq for p in ALL_TYPE_IIS):
            continue
        ks = {seq[i : i + k] for i in range(len(seq) - k + 1)}
        if ks & seen_kmers:
            continue
        mfe_v = _mfe(seq)
        if mfe_v < min(p003_mfe - 4.0, -10.0):
            continue
        chosen.append(seq)
        seen_kmers |= ks

    assert len(chosen) == N_VARIANTS, f"{tag_name}: only found {len(chosen)}/{N_VARIANTS}"
    rows = []
    for idx, seq in enumerate(chosen, 1):
        worst = max(_max_shared_substr(seq, o) for j, o in enumerate(chosen, 1) if j != idx)
        assert worst <= max_kmer, f"{tag_name} variant {idx} worst kmer {worst} > {max_kmer}"
        rows.append(
            {
                "tag": tag_name,
                "variant_id": f"{prefix}{idx:02d}",
                "tag_aa": aa,
                "tag_nt": seq,
                "is_p003_seed": "1" if idx == 1 else "0",
                "gc": f"{_gc(seq):.4f}",
                "human_cai": f"{_cai(seq):.4f}",
                "tag_mfe_kcal": f"{_mfe(seq):.2f}",
                "max_shared_kmer_nt": str(worst),
                "decided_by": DECIDED_BY,
                "implemented_by": IMPLEMENTED_BY,
            }
        )
    return rows


def _context_ok(
    flank5: str,
    cas_before: str,
    cas_after: str,
    flank3: str,
    mfe_before: float,
) -> tuple[bool, float]:
    """Verify full surrounding context (40 nt each side + 153-nt cassette) introduces no defects."""
    f5_inner = flank5[len(qc.ESP3I_5) :] if flank5.startswith(qc.ESP3I_5) else flank5
    f3_inner = flank3[: -len(qc.ESP3I_3)] if flank3.endswith(qc.ESP3I_3) else flank3
    win_before = f5_inner[-40:] + cas_before + f3_inner[:40]
    win_after = f5_inner[-40:] + cas_after + f3_inner[:40]
    # Zero internal core Type IIS sites anywhere in cassette+flanks; no new extra Type IIS sites
    if any(p in win_after for p in CORE_TYPE_IIS):
        return False, 0.0
    if any((p in win_after) and (p not in win_before) for p in EXTRA_TYPE_IIS):
        return False, 0.0
    # Zero new canonical splice donors, poly(A)/RBP motifs, or 5-nt homopolymers
    if len(DONOR_RE.findall(win_after)) > len(DONOR_RE.findall(win_before)):
        return False, 0.0
    if len(RBP_RE.findall(win_after)) > len(RBP_RE.findall(win_before)):
        return False, 0.0
    if len(HOMOPOLY5_RE.findall(win_after)) > len(HOMOPOLY5_RE.findall(win_before)):
        return False, 0.0
    # No new Tn5 mosaic-end hit (edit distance <= 3)
    if sc.me_distance(win_after) <= sc.ME_MAX_REFUSED and sc.me_distance(
        win_after
    ) < sc.me_distance(win_before):
        return False, 0.0
    # Keep 50-bp GC within spec (never raise above max(before, 0.80))
    gc_before = max(sc.gc_profile(win_before, 50))
    gc_after = max(sc.gc_profile(win_after, 50))
    if gc_after > max(gc_before, 0.80):
        return False, 0.0
    # Check local mRNA folding across ±20 nt flanks + 153-nt cassette (no deep hairpin collapse)
    mfe_after = _mfe(flank5[-20:] + cas_after + flank3[:20])
    if mfe_after < mfe_before - 6.0:
        return False, mfe_after
    return True, mfe_after


def _load_baseline_arms() -> list[dict]:
    """Load all 3,386 baseline rung inserts at INPUT_REF (with pre-palette diversified linkers)."""
    design_of_member = {
        r["candidate_id"]: r["design_id"]
        for r in csv.DictReader((HERE / "candidate_manifest_tranches.tsv").open(), delimiter="\t")
    }
    decisions = arm_ids.load_decisions()
    pmol_of_arm = {}
    if PLAN_TSV.exists():
        for r in csv.DictReader(PLAN_TSV.open(), delimiter="\t"):
            pmol_of_arm[r["arm_id"]] = float(r["pool_ng_per_pool_x3.5"]) / float(r["vector_bp"])
    arms = []
    for rung in sc.RUNGS:
        fa_text = sc.git_show(f"{sc.REL}/constructs_l1_{rung}.fasta", sc.RUNG_REFS[rung])
        tsv_text = sc.git_show(f"{sc.REL}/constructs_l1_{rung}.tsv", sc.RUNG_REFS[rung])
        by_sha: dict[str, list[dict]] = defaultdict(list)
        for r in csv.DictReader(tsv_text.splitlines(), delimiter="\t"):
            by_sha[r["protein_sha256"]].append(r)
        for rec in fa_text.split(">")[1:]:
            _, seq = rec.split("\n", 1)
            seq = seq.replace("\n", "").upper()
            five, orf, three = sc.split_insert(seq)
            prot = seqtools.translate(orf).rstrip("*")
            psha = hashlib.sha256(prot.encode()).hexdigest()
            row = by_sha[psha][0]
            did = row.get("design_id") or design_of_member.get(row["candidate_id"], "")
            if not did.startswith("l1-p"):
                did = design_of_member.get(row["candidate_id"], did)
            aid = arm_ids.arm_id_for(rung, row, did, decisions)
            c_idx = prot.find(qc.P003_CASSETTE_PEPTIDE)
            assert c_idx >= 0, f"{aid}: cassette missing"
            lo, hi = 3 * c_idx, 3 * (c_idx + len(qc.P003_CASSETTE_PEPTIDE))
            cas = orf[lo:hi]
            flank5 = five + orf[:lo]
            flank3 = orf[hi:] + three
            arms.append(
                {
                    "arm_id": aid,
                    "design_id": did,
                    "gene_symbol": row["gene_symbol"],
                    "rung": rung,
                    "pmol": pmol_of_arm.get(aid, 1.0),
                    "cas": cas,
                    "flank5": flank5,
                    "flank3": flank3,
                }
            )
    arm_ids.check_unique(a["arm_id"] for a in arms)
    # Sort high molar share first within each rung for optimal pool-share balancing
    arms.sort(key=lambda a: (a["rung"], -a["pmol"], a["arm_id"]))
    return arms


def assign_palette(
    arms: list[dict], spy_rows: list[dict[str, str]], alfa_rows: list[dict[str, str]]
) -> list[dict[str, str]]:
    """Assign balanced, orthogonal, full-context-verified (spytag_id, alfa_id) to every arm."""
    spy_nt = {r["variant_id"]: r["tag_nt"] for r in spy_rows}
    alfa_nt = {r["variant_id"]: r["tag_nt"] for r in alfa_rows}
    spy_ids = [r["variant_id"] for r in spy_rows]
    alfa_ids = [r["variant_id"] for r in alfa_rows]

    spy_pmol: dict[str, float] = {s: 0.0 for s in spy_ids}
    alfa_pmol: dict[str, float] = {a: 0.0 for a in alfa_ids}
    spy_rung: Counter[tuple[str, str]] = Counter()
    alfa_rung: Counter[tuple[str, str]] = Counter()
    pair_cnt: Counter[tuple[str, str]] = Counter()
    gene_spy: dict[str, set[str]] = defaultdict(set)
    gene_alfa: dict[str, set[str]] = defaultdict(set)

    out_rows = []
    for arm in arms:
        cas0 = arm["cas"]
        f5, f3 = arm["flank5"], arm["flank3"]
        mfe0 = _mfe(f5[-20:] + cas0 + f3[:20])
        g, rung, w = arm["gene_symbol"], arm["rung"], arm["pmol"]

        # Rank all 400 (spy, alfa) pairs by sibling separation, rung balance, molar balance, pair diversity
        cands = []
        for s in spy_ids:
            s_sib = 1 if s in gene_spy[g] else 0
            for a in alfa_ids:
                a_sib = 1 if a in gene_alfa[g] else 0
                score = (
                    s_sib + a_sib,
                    spy_rung[(rung, s)] + alfa_rung[(rung, a)],
                    pair_cnt[(s, a)],
                    round(spy_pmol[s] + alfa_pmol[a], 8),
                    s,
                    a,
                )
                cands.append((score, s, a))
        cands.sort(key=lambda x: x[0])

        picked = None
        for _, s, a in cands:
            cas1 = cas0[:15] + spy_nt[s] + cas0[63:93] + alfa_nt[a] + cas0[138:]
            ok, mfe1 = _context_ok(f5, cas0, cas1, f3, mfe0)
            if ok:
                picked = (s, a, mfe1)
                break
        assert picked is not None, (
            f"{arm['arm_id']}: no (spy, alfa) pair passed full-context screen"
        )
        s, a, mfe1 = picked
        spy_pmol[s] += w
        alfa_pmol[a] += w
        spy_rung[(rung, s)] += 1
        alfa_rung[(rung, a)] += 1
        pair_cnt[(s, a)] += 1
        gene_spy[g].add(s)
        gene_alfa[g].add(a)
        out_rows.append(
            {
                "arm_id": arm["arm_id"],
                "design_id": arm["design_id"],
                "gene_symbol": g,
                "rung": rung,
                "spytag_id": s,
                "alfa_id": a,
                "spytag_nt": spy_nt[s],
                "alfa_nt": alfa_nt[a],
                "cassette_mfe_before": f"{mfe0:.2f}",
                "cassette_mfe_after": f"{mfe1:.2f}",
                "decided_by": DECIDED_BY,
                "implemented_by": IMPLEMENTED_BY,
            }
        )
    out_rows.sort(key=lambda r: r["arm_id"])
    return out_rows


def _to_tsv(rows: list[dict[str, str]], cols: list[str]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="verify committed tables reproduce")
    args = ap.parse_args(argv)

    spy_rows = generate_tag_palette(
        "SpyTag003", SPYTAG_AA, P003_SPYTAG_NT, max_kmer=14, seed_offset=1
    )
    alfa_rows = generate_tag_palette("P-ALFA-P", ALFA_AA, P003_ALFA_NT, max_kmer=11, seed_offset=2)
    palette_rows = spy_rows + alfa_rows
    arms = _load_baseline_arms()
    assign_rows = assign_palette(arms, spy_rows, alfa_rows)

    pal_txt = _to_tsv(palette_rows, PALETTE_COLS)
    asg_txt = _to_tsv(assign_rows, ASSIGN_COLS)

    if args.check:
        stale = []
        if not OUT_PALETTE.exists() or OUT_PALETTE.read_text() != pal_txt:
            stale.append(OUT_PALETTE.name)
        if not OUT_ASSIGN.exists() or OUT_ASSIGN.read_text() != asg_txt:
            stale.append(OUT_ASSIGN.name)
        if stale:
            raise SystemExit(f"stale: {stale}; rerun assign_l1_tag_palette.py")
        print(f"{len(palette_rows)} palette variants, {len(assign_rows)} assignments reproduce")
        return 0

    OUT_PALETTE.write_text(pal_txt)
    OUT_ASSIGN.write_text(asg_txt)
    spy_cnt = Counter(r["spytag_id"] for r in assign_rows)
    alfa_cnt = Counter(r["alfa_id"] for r in assign_rows)
    pair_cnt = Counter((r["spytag_id"], r["alfa_id"]) for r in assign_rows)
    print(
        f"Wrote {len(palette_rows)} palette variants ({OUT_PALETTE.name}) and "
        f"{len(assign_rows)} full-context assignments ({OUT_ASSIGN.name}):\n"
        f"  SpyTag003 counts: min={min(spy_cnt.values())}, max={max(spy_cnt.values())} (max k-mer <= 14 nt)\n"
        f"  P-ALFA-P  counts: min={min(alfa_cnt.values())}, max={max(alfa_cnt.values())} (max k-mer <= 11 nt)\n"
        f"  Distinct (SpyTag, ALFA) pairs used: {len(pair_cnt)}/400 (max per pair={max(pair_cnt.values())})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
