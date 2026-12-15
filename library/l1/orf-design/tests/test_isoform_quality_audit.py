"""Unit tests and offline CI gate for library/l1/orf-design/audit_isoform_quality.py."""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import audit_isoform_quality as aiq  # noqa: E402


def test_flags_uncurated_havana_tagene_micro_indel():
    verdict, rationale = aiq.classify_isoform(
        gtf_source="havana_tagene",
        ccds_id="",
        panel_source="ensembl_only",
        panel_tier="prediction_only",
        peptide_tier="not_detected",
        trifid_score=0.7181,
        diff_aa=1,
        iso_len=804,
        ref_len=805,
        iso_n_tm=1,
        ref_n_tm=1,
        tsl="",
    )
    assert verdict == "FAIL_TAGENE_UNCURATED"
    assert "havana_tagene" in rationale


def test_flags_ensembl_only_tm_losing_truncation():
    verdict, rationale = aiq.classify_isoform(
        gtf_source="havana",
        ccds_id="",
        panel_source="ensembl_only",
        panel_tier="observed",
        peptide_tier="not_detected",
        trifid_score=0.0042,
        diff_aa=465,
        iso_len=275,
        ref_len=730,
        iso_n_tm=5,
        ref_n_tm=12,
        tsl="",
    )
    assert verdict == "FAIL_BROKEN_TM_TRUNCATION"
    assert "tm=12->5" in rationale


def test_flags_ensembl_only_uncurated_micro_indel():
    verdict, _ = aiq.classify_isoform(
        gtf_source="havana",
        ccds_id="",
        panel_source="ensembl_only",
        panel_tier="observed",
        peptide_tier="not_detected",
        trifid_score=0.6664,
        diff_aa=3,
        iso_len=801,
        ref_len=798,
        iso_n_tm=1,
        ref_n_tm=1,
        tsl="4",
    )
    assert verdict == "FAIL_UNCURATED_MICRO_INDEL"


def test_allows_uniprot_curated_small_diff_biological_isoform():
    # e.g., EDA-A2 (Q92838-3, -2 aa receptor-switching splice isoform)
    verdict, _ = aiq.classify_isoform(
        gtf_source="ensembl_havana",
        ccds_id="CCDS14415",
        panel_source="both",
        panel_tier="observed",
        peptide_tier="not_detected",
        trifid_score=1.0,
        diff_aa=2,
        iso_len=389,
        ref_len=391,
        iso_n_tm=1,
        ref_n_tm=1,
        tsl="1",
    )
    assert verdict == "PASS"


def test_all_active_isoforms_have_fresh_passing_quality_audit():
    """Offline CI gate: every active isoform in library_manifest_l1.tsv must have a
    SHA-verified, non-failing entry in isoform_quality_audit.tsv and matching summary JSON.
    """
    with (HERE / "library_manifest_l1.tsv").open() as fh:
        manifest_rows = list(csv.DictReader(fh, delimiter="\t"))
    active_isos = {r["candidate_id"]: r for r in manifest_rows if r["candidate_set"] == "isoform"}
    assert active_isos, "Expected active isoform rows in library_manifest_l1.tsv"

    audit_tsv = HERE / "isoform_quality_audit.tsv"
    assert audit_tsv.exists(), (
        "Missing isoform_quality_audit.tsv. Run `audit_isoform_quality.py --fail-on-fail`."
    )
    with audit_tsv.open() as fh:
        audit_rows = list(csv.DictReader(fh, delimiter="\t"))
    audit_by_id = {r["candidate_id"]: r for r in audit_rows}
    assert len(audit_by_id) == len(audit_rows), (
        "Duplicate candidate_id in isoform_quality_audit.tsv"
    )

    missing = sorted(set(active_isos) - set(audit_by_id))
    stale = sorted(set(audit_by_id) - set(active_isos))
    assert not missing and not stale, (
        f"isoform_quality_audit.tsv is out of sync with library_manifest_l1.tsv "
        f"(missing={missing[:5]}, stale={stale[:5]}). "
        "Re-run `audit_isoform_quality.py --fail-on-fail`."
    )

    mismatches: list[str] = []
    failing: list[str] = []
    for cid, mrow in sorted(active_isos.items()):
        arow = audit_by_id[cid]
        for field in ("gene_symbol", "transcript", "sequence_sha256"):
            if arow.get(field) != mrow.get(field):
                mismatches.append(
                    f"{cid}.{field}: audit={arow.get(field)!r} != manifest={mrow.get(field)!r}"
                )
        if arow.get("sha_verified") != "True":
            mismatches.append(f"{cid}: sha_verified={arow.get('sha_verified')!r}")
        if arow.get("verdict") in aiq.FAIL_VERDICTS:
            failing.append(
                f"{cid} ({mrow['gene_symbol']} {mrow['transcript']}: {arow.get('verdict')})"
            )

    assert not mismatches, (
        "Isoform quality audit rows do not match library_manifest_l1.tsv "
        f"({len(mismatches)} mismatch(es), first 5: {mismatches[:5]}). "
        "Re-run `audit_isoform_quality.py --fail-on-fail`."
    )
    assert not failing, (
        f"Active isoforms failing quality gate are blocked by CI ({len(failing)}): {failing[:10]}"
    )

    summary = json.loads((HERE / "isoform_quality_audit_summary.json").read_text())
    expected_counts = dict(sorted(Counter(r["verdict"] for r in audit_rows).items()))
    assert summary["total_audited"] == len(audit_rows)
    assert summary["verdict_counts"] == expected_counts
    assert summary["failing_isoforms"] == []
