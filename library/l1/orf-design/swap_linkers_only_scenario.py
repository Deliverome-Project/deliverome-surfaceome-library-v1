"""Barcode-swap model for the linkers-only counterfactual (p003 tag codons, diversified linkers).

Starts from the order of record (``audit_domestication_barcodes.RECODED_KEY``), keeps every
construct's diversified ``GGGGS`` linkers and diversified snorkel module DNA intact, and reverts
only the ``SpyTag003`` (aa 5..21) and ``P-ALFA-P`` (aa 31..46) tag codons back to p003's single
encoding (``build_constructs.CASSETTE``), then runs ``l1_swap_pool_model`` unchanged.

    uv run --locked python swap_linkers_only_scenario.py
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

import audit_domestication_barcodes as audit
import l1_swap_pool_model as model
from build_constructs import CASSETTE, CASSETTE_AA, ENZYMES
from swap_nothing_diversified_scenario import span_of

from deliverome_analysis.cloning import seqtools

HERE = Path(__file__).resolve().parent
OUT = HERE / "swap_linkers_only_scenario.json"

SPY_SLICE = slice(3 * 5, 3 * 21)
ALFA_SLICE = slice(3 * 31, 3 * 46)


def revert_tags_only(insert: str) -> str:
    """Keep diversified linkers and snorkel module, revert SpyTag003 + P-ALFA-P to p003 codons."""
    span = span_of(insert, CASSETTE_AA)
    assert span is not None, "no cassette"
    cas = insert[span[0] : span[1]]
    new_cas = (
        cas[: SPY_SLICE.start]
        + CASSETTE[SPY_SLICE]
        + cas[SPY_SLICE.stop : ALFA_SLICE.start]
        + CASSETTE[ALFA_SLICE]
        + cas[ALFA_SLICE.stop :]
    )
    new = insert[: span[0]] + new_cas + insert[span[1] :]
    old_c, _ = audit.coding_of(insert)
    new_c, err = audit.coding_of(new)
    assert not err and seqtools.translate(new_c) == seqtools.translate(old_c), "protein changed"

    def sites(s: str) -> list[tuple[str, int]]:
        return sorted((e, st) for e, st, _ in seqtools.find_sites(s, ENZYMES))

    assert sites(new) == sites(insert), "Type IIS sites changed"
    return new


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--detail-dir", type=Path, default=None, help="per-insert model tables")
    a = ap.parse_args(argv)

    rec, digest = audit.recoded_inserts(None)
    assert digest == audit.RECODED_SHA256, "order of record changed"
    inserts = {r["key"]: r["insert"] for r in rec}
    new = {k: revert_tags_only(ins) for k, ins in inserts.items()}

    detail = a.detail_dir or Path(tempfile.mkdtemp(prefix="swap-linkers-only-"))
    detail.mkdir(parents=True, exist_ok=True)
    real_recoded = audit.recoded_inserts
    audit.recoded_inserts = lambda _p: (
        [{**r, "insert": new[r["key"]]} for r in rec],
        audit.RECODED_SHA256,
    )
    model.OUT_TSV = detail / "l1_swap_pool_model.tsv"
    model.OUT_PAIRS = detail / "l1_swap_pool_pairs.tsv"
    model.OUT_JSON = detail / "l1_swap_pool_model_summary.json"
    model.plot = lambda *args, **kwargs: None
    try:
        model.main()
    finally:
        audit.recoded_inserts = real_recoded
    summary = json.loads(model.OUT_JSON.read_text())
    OUT.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary["library_fraction_wrong_protein"], indent=2))
    print(f"wrote {OUT.name}; per-insert tables in {detail}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
