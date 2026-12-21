"""Unit tests for library/l1/orf-design/audit_ortholog_quality.py."""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import audit_ortholog_quality as aoq  # noqa: E402

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_PROTEOFORM_MATCHES = frozenset({"identical", "ours_by_construction", "contained"})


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


def test_canonical_mouse_swissprot_not_overwritten_by_shorter_lower_identity_alt():
    """Genuine reviewed canonical Swiss-Prot mouse biology (e.g. OLR1 3-repeat neck, FCER2 stalk
    repeat, CD33 canonical tail) with zero critical feature losses must not be marked BROKEN
    in favor of a shorter minor splice isoform or unreviewed XP_ prediction."""
    human = "M" + "QWERTYIPASDFGHKLCVNM" * 5  # 101 aa
    canonical_mouse = human[:40] + "STALKREPEATSTALKREPEATSTALKREP" + human[40:]  # +30 aa neck
    lower_id_xp = human[:40] + "XXXXXXXXXXXXXXXXXXXX" + human[60:]  # same len, worse identity

    aligner = aoq.make_aligner()
    cur_m = aoq.align_human_ortholog(human, canonical_mouse, aligner)
    cur_c = aoq.evaluate_feature_collisions(cur_m, [], human, len(human))
    alt_m = aoq.align_human_ortholog(human, lower_id_xp, aligner)
    alt_c = aoq.evaluate_feature_collisions(alt_m, [], human, len(human))

    verdict, _ = aoq.classify_ortholog(
        cur_m,
        cur_c,
        {"accession": "XP_017176789.1", "metrics": alt_m, "collisions": alt_c},
        human_uniprot_len=len(human),
        matches_canonical_sp=True,
    )
    assert verdict == "WARN_UNRESOLVED_DEFECT"


def test_all_active_orthologs_have_fresh_passing_refseq_audit():
    """Offline CI gate: every active ortholog in library_manifest_l1.tsv must have a
    SHA-verified, non-broken entry in ortholog_quality_audit.tsv and matching summary JSON.
    """
    manifest_rows = list(csv.DictReader((HERE / "library_manifest_l1.tsv").open(), delimiter="\t"))
    active_orths = {r["candidate_id"]: r for r in manifest_rows if r["candidate_set"] == "ortholog"}
    assert active_orths, "Expected active ortholog rows in library_manifest_l1.tsv"

    audit_rows = list(csv.DictReader((HERE / "ortholog_quality_audit.tsv").open(), delimiter="\t"))
    audit_by_id = {r["candidate_id"]: r for r in audit_rows}
    assert len(audit_by_id) == len(audit_rows), (
        "Duplicate candidate_id in ortholog_quality_audit.tsv"
    )

    missing = sorted(set(active_orths) - set(audit_by_id))
    stale = sorted(set(audit_by_id) - set(active_orths))
    assert not missing and not stale, (
        f"ortholog_quality_audit.tsv is out of sync with library_manifest_l1.tsv "
        f"(missing={missing[:5]}, stale={stale[:5]}). "
        "Re-run `audit_ortholog_quality.py --fail-on-broken`."
    )

    mismatches: list[str] = []
    broken: list[str] = []
    for cid, mrow in sorted(active_orths.items()):
        arow = audit_by_id[cid]
        for field in ("species", "gene_symbol", "transcript", "sequence_sha256"):
            if arow.get(field) != mrow.get(field):
                mismatches.append(
                    f"{cid}.{field}: audit={arow.get(field)!r} != manifest={mrow.get(field)!r}"
                )
        if arow.get("sha_verified") != "True":
            mismatches.append(f"{cid}: sha_verified={arow.get('sha_verified')!r}")
        if arow.get("verdict") == "FAIL_BROKEN_REFSEQ_FIX":
            broken.append(
                f"{cid} ({mrow['species']}:{mrow['gene_symbol']} -> {arow.get('best_alt_acc')})"
            )

    assert not mismatches, (
        "Ortholog audit rows do not match the current library_manifest_l1.tsv sequences "
        f"({len(mismatches)} mismatch(es), first 5: {mismatches[:5]}). "
        "Re-run `audit_ortholog_quality.py --fail-on-broken`."
    )
    assert not broken, (
        f"Active orthologs with RefSeq-fixable gene-model defects are blocked by CI: {broken}"
    )

    summary = json.loads((HERE / "ortholog_quality_audit_summary.json").read_text())
    expected_counts = dict(Counter(r["verdict"] for r in audit_rows))
    assert summary["total_audited"] == len(audit_rows)
    assert summary["verdict_counts"] == expected_counts
    assert summary["fail_broken_refseq_fix"] == []


def test_all_active_members_have_valid_coding_topology_and_proteoform_integrity():
    """Offline CI gate: every active library sequence (human references, isoforms,
    giant truncations, and orthologs) must have an intact start-Met standard-AA sequence
    matching its SHA-256, exact-length DeepTMHMM v1 topology, and valid proteoform match.
    """
    manifest_rows = list(csv.DictReader((HERE / "library_manifest_l1.tsv").open(), delimiter="\t"))
    natives = aoq.load_native_sequences_by_sha(HERE / "tag_refold_natives.tsv")
    assert manifest_rows, "library_manifest_l1.tsv is empty"

    errors: list[str] = []
    for r in manifest_rows:
        cid = r["candidate_id"]
        sha = r["sequence_sha256"]
        seq = natives.get(sha)
        if not seq:
            errors.append(f"{cid}: sequence_sha256 {sha[:12]} missing from tag_refold_natives.tsv")
            continue
        if hashlib.sha256(seq.encode()).hexdigest() != sha:
            errors.append(f"{cid}: native_seq SHA-256 mismatch")
        if len(seq) != int(r["ordered_length_aa"]):
            errors.append(
                f"{cid}: len(seq)={len(seq)} != ordered_length_aa={r['ordered_length_aa']}"
            )
        if not seq.startswith("M"):
            errors.append(f"{cid}: sequence does not start with Met ({seq[:6]!r})")
        bad_chars = set(seq) - STANDARD_AA
        if bad_chars:
            errors.append(f"{cid}: non-standard residues {sorted(bad_chars)}")
        if r["topology_tool"] != "deeptmhmm_v1":
            errors.append(f"{cid}: unexpected topology_tool={r['topology_tool']!r}")
        if int(r["topology_length_aa"]) != int(r["ordered_length_aa"]):
            errors.append(
                f"{cid}: topology_length_aa={r['topology_length_aa']} != "
                f"ordered_length_aa={r['ordered_length_aa']}"
            )
        if r["structure_proteoform_match"] not in ALLOWED_PROTEOFORM_MATCHES:
            errors.append(
                f"{cid}: invalid structure_proteoform_match={r['structure_proteoform_match']!r}"
            )

    assert not errors, (
        f"Active member sequence/topology integrity failed ({len(errors)} error(s), "
        f"first 10: {errors[:10]})"
    )
