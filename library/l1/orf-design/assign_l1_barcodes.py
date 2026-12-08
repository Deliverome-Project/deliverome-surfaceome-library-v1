#!/usr/bin/env python3
"""Deterministically assign real, ViennaRNA-accessible 20-nt barcodes from the reserved L1 block.

Every ordered L1 arm receives a unique 20-nt ``[ACGT]`` barcode drawn exclusively from the
3,644 provisionally reserved L1 barcodes (``l1_barcode_block_provisional.tsv`` +
``l1_barcode_block_extension_2026-11-15.tsv``), all of which already pass Type IIS, splice-donor,
miRNA-seed, RBP-motif, and prefix Hamming-3 screens. Before assignment, each barcode is
additionally screened in its exact ``p0076`` readout + 3' flanking context with ViennaRNA
partition-function folding (``mean_unpaired >= 0.28``) so strongly self-folding barcodes are
skipped using the spare capacity in the reserved block.

Assignments are keyed by permanent ``arm_id`` (sorted) and written to ``l1_barcode_assignments.tsv``.
``synthesis_compliance.py`` stamps these real barcodes into every ordered insert so zero ``N``
placeholder bases remain in the synthesis FASTA, construct catalog, or assembled plasmids.

    uv run --locked python assign_l1_barcodes.py           # assign & write l1_barcode_assignments.tsv
    uv run --locked python assign_l1_barcodes.py --check   # verify committed table reproduces
"""

from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path

from Bio import SeqIO

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l1_arm_ids as arm_ids  # noqa: E402

from deliverome_analysis.cloning import plasmid_qc as qc  # noqa: E402
from deliverome_analysis.cloning import seqtools  # noqa: E402

BLOCK_TSV = HERE / "l1_barcode_block_provisional.tsv"
EXT_TSV = HERE / "l1_barcode_block_extension_2026-11-15.tsv"
BACKBONE_GB = HERE / "p0076_EF1a_IRES_puro_backbone.gb"
OUT_TSV = HERE / "l1_barcode_assignments.tsv"

MIN_UNPAIRED = 0.28
DONOR_RE = re.compile(r"GT[AG]AGT")
POLYA = ("AATAAA", "ATTAAA")
RUNGS = ("nterm", "multipass", "type3", "internal", "cterm")

DECIDED_BY = (
    "Becca Carlson, 2026-12-07 (assign real L1 barcodes from reserved block; zero N in plasmids)"
)
IMPLEMENTED_BY = "Antigravity session, 2026-12-07 (assign_l1_barcodes.py)"

COLUMNS = [
    "arm_id",
    "design_id",
    "gene_symbol",
    "rung",
    "barcode",
    "pool_index",
    "reservation_id",
    "bc_mean_unpaired",
    "bc_mfe_kcal",
    "decided_by",
    "implemented_by",
]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_reserved_pool() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for p in (BLOCK_TSV, EXT_TSV):
        if p.exists():
            rows.extend(_read_tsv(p))
    return rows


def load_built_arms() -> list[dict[str, str]]:
    decisions = arm_ids.load_decisions()
    design_of_member = {
        r["candidate_id"]: r["design_id"]
        for r in _read_tsv(HERE / "candidate_manifest_tranches.tsv")
    }
    arms: list[dict[str, str]] = []
    for rung in RUNGS:
        tsv_path = HERE / f"constructs_l1_{rung}.tsv"
        for r in _read_tsv(tsv_path):
            did = r.get("design_id") or design_of_member.get(r["candidate_id"], "")
            if not did.startswith("l1-p"):
                did = design_of_member.get(r["candidate_id"], did)
            aid = arm_ids.arm_id_for(rung, r, did, decisions)
            arms.append(
                {
                    "arm_id": aid,
                    "design_id": did,
                    "gene_symbol": r["gene_symbol"],
                    "rung": rung,
                }
            )
    arm_ids.check_unique(a["arm_id"] for a in arms)
    arms.sort(key=lambda a: a["arm_id"])
    return arms


def screen_barcodes(pool: list[dict[str, str]]) -> list[dict[str, str]]:
    import RNA

    bb = str(SeqIO.read(str(BACKBONE_GB), "genbank").seq).upper()
    right_flank = bb[
        qc.P0076_SLOT_START + qc.BACKBONE_SLOT_LEN : qc.P0076_SLOT_START + qc.BACKBONE_SLOT_LEN + 80
    ]
    ro_tpl = qc.l1_readout("N" * 20)
    bc_i = ro_tpl.index("N" * 20)
    left_ro, right_ro = ro_tpl[:bc_i], ro_tpl[bc_i + 20 :]
    left40 = left_ro[-40:]
    right40 = (right_ro + right_flank)[:40]

    passing: list[dict[str, str]] = []
    for row in pool:
        bc = row["barcode"].strip().upper()
        if len(bc) != 20 or set(bc) - {"A", "C", "G", "T"}:
            continue
        ctx = left_ro + bc + right_ro + right_flank[:20]
        if seqtools.find_sites(ctx, list(qc.DOMESTICATION_ENZYMES)):
            continue
        local = left_ro[-6:] + bc + right_ro[:6]
        if any(p in local for p in POLYA) or DONOR_RE.search(local):
            continue
        win = (left40 + bc + right40).replace("T", "U")
        fc = RNA.fold_compound(win)
        _ss, mfe = fc.mfe()
        fc.pf()
        bpp = fc.bpp()
        L = len(win)
        rel_s = len(left40)
        unp = []
        for i in range(rel_s + 1, rel_s + 21):
            paired = sum(bpp[j][i] for j in range(1, i)) + sum(
                bpp[i][j] for j in range(i + 1, L + 1)
            )
            unp.append(max(0.0, 1.0 - paired))
        mean_unp = sum(unp) / 20.0
        if mean_unp < MIN_UNPAIRED:
            continue
        passing.append(
            {
                "barcode": bc,
                "pool_index": row["pool_index"],
                "reservation_id": row["construct"],
                "bc_mean_unpaired": f"{mean_unp:.4f}",
                "bc_mfe_kcal": f"{mfe:.2f}",
            }
        )
    return passing


def build_tsv_text() -> tuple[str, int, int]:
    arms = load_built_arms()
    pool = load_reserved_pool()
    passing = screen_barcodes(pool)
    if len(passing) < len(arms):
        raise SystemExit(
            f"Only {len(passing)} barcodes pass MIN_UNPAIRED={MIN_UNPAIRED}, need {len(arms)}"
        )
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for arm, bc_info in zip(arms, passing, strict=False):
        w.writerow(
            {
                **arm,
                **bc_info,
                "decided_by": DECIDED_BY,
                "implemented_by": IMPLEMENTED_BY,
            }
        )
    return buf.getvalue(), len(arms), len(passing)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="verify committed assignments reproduce")
    args = ap.parse_args(argv)
    text, n_arms, n_pass = build_tsv_text()
    if args.check:
        if not OUT_TSV.exists() or OUT_TSV.read_text(encoding="utf-8") != text:
            raise SystemExit(f"stale: {OUT_TSV.name}; rerun assign_l1_barcodes.py")
        print(f"{n_arms} real barcodes verified ({n_pass} passing ViennaRNA >= {MIN_UNPAIRED})")
        return 0
    OUT_TSV.write_text(text, encoding="utf-8")
    print(
        f"Assigned {n_arms} real barcodes to {OUT_TSV.name} "
        f"({n_pass} passed ViennaRNA >= {MIN_UNPAIRED} out of 3,644 reserved; {n_pass - n_arms} spare)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
