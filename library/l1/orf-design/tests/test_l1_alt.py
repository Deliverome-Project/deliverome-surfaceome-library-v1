"""Offline verification tests for the parallel l1-alt (2x ALFA) library build."""

from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path

S4E9 = Path(__file__).resolve().parents[1]
if str(S4E9) not in sys.path:
    sys.path.insert(0, str(S4E9))

import build_l1_alt as alt  # noqa: E402
import synthesis_compliance as sc  # noqa: E402

from deliverome_analysis.cloning import plasmid_qc as qc  # noqa: E402
from deliverome_analysis.cloning import seqtools  # noqa: E402


def test_l1_alt_fixed_alfa_tags_are_diverged_and_clean() -> None:
    """Fixed ALFA1 and validated p003 ALFA2 translate identically with 0 shared codons and <= 4 nt k-mers."""
    a1, a2 = alt.ALFA1_NT, alt.ALFA2_NT
    assert len(a1) == len(a2) == 3 * len(alt.ALFA_AA)
    assert seqtools.translate(a1) == alt.ALFA_AA
    assert seqtools.translate(a2) == alt.ALFA_AA
    assert sum(a1[i : i + 3] == a2[i : i + 3] for i in range(0, len(a1), 3)) == 0
    s1 = {a1[i : i + 5] for i in range(len(a1) - 4)}
    assert not any(a2[i : i + 5] in s1 for i in range(len(a2) - 4))
    for nt in (a1, a2):
        assert not seqtools.find_sites(nt, list(qc.DOMESTICATION_ENZYMES))
        assert not sc.DONOR.search(nt) and not sc.DONOR.search(sc.rc(nt))
        assert not any(m in nt or sc.rc(m) in nt for m in sc.POLYA)


def test_l1_alt_summary_encodings_and_catalog_match() -> None:
    """Committed l1-alt summary, diversified encodings, SignalP igk_swap rescues, and catalog agree."""
    summary = json.loads((S4E9 / "l1_alt_summary.json").read_text(encoding="utf-8"))
    n_inserts = int(summary["inserts"])
    assert n_inserts > 3000
    assert summary["not_accepted"] == 0
    assert summary["seam_edits"] == 0
    n_swaps = summary["igk_swaps_rescued_for_2xalfa"]
    assert summary["unique_cassette_encodings"] == n_inserts
    assert summary["unique_mid_linkers"] == n_inserts
    assert summary["synthesis_category"].get("High", 0) <= 24

    with (S4E9 / "l1_alt_igk_swaps.tsv").open(encoding="utf-8") as fh:
        swaps = list(csv.DictReader(fh, delimiter="\t"))
    assert len(swaps) == n_swaps
    for sw in swaps:
        assert sw["igk_pred"] == "SP"
        assert float(sw["igk_prob"]) >= 0.50

    with (S4E9 / "l1_alt_cassette_encodings.tsv").open(encoding="utf-8") as fh:
        encs = {r["arm_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert len(encs) == n_inserts
    cas_aa = alt.cassette_aa(summary["cassette_name"])
    seen_mids: set[str] = set()
    for er in encs.values():
        assert er["alfa1_nt"] == alt.ALFA1_NT
        assert er["alfa2_nt"] == alt.ALFA2_NT
        assert seqtools.translate(er["cassette_nt"]) == cas_aa
        assert er["mid_nt"] not in seen_mids
        seen_mids.add(er["mid_nt"])

    with gzip.open(S4E9 / "l1_alt_order_catalog.tsv.gz", "rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == n_inserts
    assert sum(1 for r in rows if r["l1_alt_igk_rescued"] == "1") == n_swaps
    assert all("N" not in r["insert_dna"].upper() for r in rows), "N bases found in l1-alt catalog"
    for r in rows[:25]:
        assert cas_aa in r["tagged_protein_aa"]
        assert encs[r["arm_id"]]["cassette_nt"] in r["insert_dna"]
