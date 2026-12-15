"""Unit tests for library/l1/orf-design/audit_ortholog_quality.py."""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import audit_ortholog_quality as aoq  # noqa: E402


def _make_seq(prefix: str, mid: str, suffix: str) -> str:
    return prefix + mid + suffix


def test_detects_cyno_tfrc_style_exon_skip_and_disulfide_loss():
    prefix = "M" + "ACDEFGHIKLMNPQRSTVWY" * 3  # 61 aa
    exon16 = "VEKLTLDNAAFPFLAYSGIPAVSFCFCE"  # 28 aa (Cys at +25, +27)
    suffix = "DTDYPYLGTTMDTYKELVERIPELNKVARAAAEVAGQFVIKLTH"  # 44 aa
    human = _make_seq(prefix, exon16, suffix)
    broken_cyno = _make_seq(prefix, "", suffix)
    refseq_cyno = _make_seq(prefix, exon16, suffix)

    c1 = len(prefix) + 25  # first C in FCFCE (1-based)
    c2 = len(prefix) + 27  # second C in FCFCE (1-based)
    feats = [
        {"type": "Disulfide bond", "start": c1, "end": c2, "description": ""},
        {"type": "Domain", "start": 20, "end": len(human) - 5, "description": "Peptidase_M28"},
    ]

    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human, broken_cyno, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, feats)
    alt_m = aoq.align_human_ortholog(human, refseq_cyno, aligner)
    alt_c = aoq.evaluate_feature_collisions(alt_m, feats)

    assert cur_m.h_unmatched_internal == 28
    assert f"DISULFID:{c1}-{c2}" in cur_c.critical
    assert alt_m.total_internal_gap == 0
    assert alt_c.n_critical == 0

    verdict, rationale = aoq.classify_ortholog(
        cur_m,
        cur_c,
        {"accession": "XP_045243212.1", "metrics": alt_m, "collisions": alt_c},
        human_uniprot_len=len(human),
    )
    assert verdict == "FAIL_BROKEN_REFSEQ_FIX"
    assert "XP_045243212.1" in rationale


def test_detects_spurious_nterm_extension_repaired_by_refseq():
    human = "M" + "QWERTYIPASDFGHKLCVNM" * 4  # 81 aa
    extended_cyno = "M" + "LLLLPPPPQQQQRRRRSSSSWWWWYYYYAA" + human[1:]  # +30 aa N-ext
    refseq_cyno = human

    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human, extended_cyno, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, [])
    alt_m = aoq.align_human_ortholog(human, refseq_cyno, aligner)
    alt_c = aoq.evaluate_feature_collisions(alt_m, [])

    assert cur_m.o_only_n == 30
    verdict, _ = aoq.classify_ortholog(
        cur_m,
        cur_c,
        {"accession": "XP_005500001.1", "metrics": alt_m, "collisions": alt_c},
        human_uniprot_len=len(human),
    )
    assert verdict == "FAIL_BROKEN_REFSEQ_FIX"


def test_genuine_species_divergence_not_called_refseq_fix():
    human = "M" + "QWERTYIPASDFGHKLCVNM" * 2 + "PPPPGGGGAAAAVVVVLLLL" + "QWERTYIPASDFGHKLCVNM" * 2
    mouse = "M" + "QWERTYIPASDFGHKLCVNM" * 2 + "QWERTYIPASDFGHKLCVNM" * 2  # -20 aa VNTR

    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human, mouse, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, [])

    verdict, _ = aoq.classify_ortholog(cur_m, cur_c, None, human_uniprot_len=len(human))
    assert verdict == "WARN_UNRESOLVED_DEFECT"


def test_human_reference_shorter_than_canonical_classified_as_info():
    sp_and_nterm = "M" + "ACDEFGHIKLMNPQRSTVWY" * 3  # 61 aa
    body = "QWERTYIPASDFGHKLCVNM" * 5  # 100 aa
    human_short = "M" + body[1:]
    mouse_full = sp_and_nterm + body

    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human_short, mouse_full, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, [])

    verdict, _ = aoq.classify_ortholog(cur_m, cur_c, None, human_uniprot_len=len(mouse_full))
    assert verdict == "INFO_HUMAN_REF_SHORTER"


def test_clean_ortholog_passes():
    human = "M" + "QWERTYIPASDFGHKLCVNM" * 5
    cyno = human[:10] + "A" + human[11:]
    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human, cyno, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, [], human, len(human))
    verdict, _ = aoq.classify_ortholog(cur_m, cur_c, None, human_uniprot_len=len(human))
    assert verdict == "PASS"


def test_isoform_length_mismatch_skips_bogus_canonical_disulfide():
    human_iso = "M" + "QWERTYIPASDFGHKLAVNM" * 4  # 81 aa (shorter isoform, no Cys at 70/78)
    ortho = human_iso[:-5]
    feats = [{"type": "Disulfide bond", "start": 70, "end": 78, "description": ""}]
    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human_iso, ortho, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, feats, human_iso, human_uniprot_len=120)
    assert cur_c.n_critical == 0


def test_rejects_refseq_alt_that_trades_internal_gap_for_larger_terminal_overhang():
    human = "M" + "QWERTYIPASDFGHKLCVNM" * 5  # 101 aa
    ortho_ins = human[:40] + "AAAAAAAAAAAAAAAAAAAA" + human[40:]  # +20 aa internal ins
    refseq_giant_overhang = (
        "M" + "PPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPPP" + human[1:]
    )  # +40 aa N-ext

    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human, ortho_ins, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, [], human, len(human))
    alt_m = aoq.align_human_ortholog(human, refseq_giant_overhang, aligner)
    alt_c = aoq.evaluate_feature_collisions(alt_m, [], human, len(human))

    assert aoq.score_candidate(cur_m, cur_c) < aoq.score_candidate(alt_m, alt_c)
    verdict, _ = aoq.classify_ortholog(
        cur_m,
        cur_c,
        {"accession": "XP_BAD", "metrics": alt_m, "collisions": alt_c},
        human_uniprot_len=len(human),
    )
    assert verdict == "WARN_UNRESOLVED_DEFECT"
