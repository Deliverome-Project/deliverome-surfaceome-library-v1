"""Verify giant_truncation_annotations.tsv stays 1:1 with active giant_truncation members."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORF = HERE.parent
if str(ORF) not in sys.path:
    sys.path.insert(0, str(ORF))

import publish_viewer_release as pvr  # noqa: E402


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_giant_truncation_annotations_cover_all_active_giants() -> None:
    tag_paths = _read_tsv(ORF / "l1_tag_paths.tsv")
    active_giants = {
        r["candidate_id"]: r
        for r in tag_paths
        if r.get("library") == "l1" and r.get("candidate_set") == "giant_truncation"
    }
    ann = pvr._load_giant_truncation_annotations()

    assert set(ann) == set(active_giants), (
        f"giant_truncation_annotations.tsv drift: "
        f"missing={sorted(set(active_giants) - set(ann))}, "
        f"extra={sorted(set(ann) - set(active_giants))}"
    )

    by_gene_labels: dict[str, list[str]] = {}
    for did, row in ann.items():
        tp = active_giants[did]
        assert row["gene_symbol"] == tp["gene_symbol"]
        assert int(row["ordered_length_aa"]) == int(tp["length_aa"])
        assert int(row["canonical_length_aa"]) > int(row["ordered_length_aa"])
        assert row["short_label"].strip()
        assert row["summary"].strip()
        by_gene_labels.setdefault(row["gene_symbol"], []).append(row["short_label"].strip())

    # Multi-construct giant genes (LRP1, STAB1) must carry distinct short labels.
    for gene, labels in by_gene_labels.items():
        assert len(labels) == len(set(labels)), f"duplicate short_label for {gene}: {labels}"


def test_apply_giant_member_proteoform_and_backfill() -> None:
    ann = pvr._load_giant_truncation_annotations()
    m_rows = [
        {
            "design_id": "l1-p3398",
            "candidate_set": "giant_truncation",
            "proteoform_json": "",
        },
        {
            "design_id": "l1-p3393",
            "candidate_set": "giant_truncation",
            "proteoform_json": "",
        },
        {
            "design_id": "l1-p0017",
            "candidate_set": "library_reference",
            "proteoform_json": json.dumps({"decision": "keep", "decided_by": "internal"}),
        },
    ]
    pvr._apply_giant_member_proteoform(m_rows, ann)
    pf_civ = json.loads(m_rows[0]["proteoform_json"])
    pf_dii = json.loads(m_rows[1]["proteoform_json"])
    pf_ref = json.loads(m_rows[2]["proteoform_json"])

    assert pf_civ["decision"] == "ectodomain truncation"
    assert pf_civ["target"] == "mLRP4 (Cluster IV)"
    assert "3289-4544" in pf_civ["reason"]
    assert pf_dii["target"] == "mLRP2 (Cluster II)"
    assert "803-1222" in pf_dii["reason"]
    assert pf_ref == {"decision": "keep"}

    a_rows = [
        {
            "design_id": "l1-p3398",
            "uniprot_canonical_acc": "",
            "uniprot_canonical_length": "",
        },
        {
            "design_id": "l1-p3405",
            "uniprot_canonical_acc": "",
            "uniprot_canonical_length": "",
        },
    ]
    pvr._backfill_giant_uniprot_annotations(a_rows, ann)
    assert a_rows[0]["uniprot_canonical_acc"] == "Q07954"
    assert a_rows[0]["uniprot_canonical_length"] == "4544"
    assert a_rows[1]["uniprot_canonical_acc"] == "Q9NY15"
    assert a_rows[1]["uniprot_canonical_length"] == "2570"
