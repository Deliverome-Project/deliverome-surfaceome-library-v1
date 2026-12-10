"""Full-vector build: catalog inserts land in p0076 intact, verified, at vector_bp."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import build_full_vectors as bfv
from Bio import SeqIO
from shuttle import DOWNSTREAM, UPSTREAM

CATALOG = bfv.read_catalog()
# one arm per rung, so every architecture is exercised without building all 3,341
SAMPLE = {}
for arm_id, row in CATALOG.items():
    SAMPLE.setdefault(row["rung"], arm_id)


def test_sample_covers_several_rungs():
    assert len(SAMPLE) >= 3


def test_each_rung_builds_and_verifies():
    for rung, arm_id in SAMPLE.items():
        row = CATALOG[arm_id]
        plasmid, problems = bfv.build_one(arm_id, row["insert_dna"], row)
        assert not problems, f"{rung} {arm_id}: {problems}"
        assert len(plasmid.seq) == int(row["vector_bp"])
        assert row["insert_dna"].upper() in plasmid.seq
        assert row["barcode"].upper() in plasmid.seq


def test_unwrap_round_trips_the_released_insert():
    arm_id = next(iter(SAMPLE.values()))
    insert = CATALOG[arm_id]["insert_dna"].upper()
    bare, problems = bfv.unwrap(insert)
    assert not problems
    assert UPSTREAM + bare + DOWNSTREAM == insert


def test_a_corrupted_insert_is_refused():
    arm_id = next(iter(SAMPLE.values()))
    row = CATALOG[arm_id]
    insert = row["insert_dna"].upper()
    broken = insert.replace(row["barcode"].upper(), "A" * len(row["barcode"]))
    plasmid, problems = bfv.build_one(arm_id, broken, row)
    assert plasmid is None
    assert any("barcode" in p for p in problems)


def test_unknown_arm_is_a_failure_not_a_skip():
    built, failures = bfv.build_all({"l1-p9999-a9": "ACGT"}, CATALOG)
    assert not built
    assert "l1-p9999-a9" in failures


def test_write_outputs(tmp_path):
    arm_id = next(iter(SAMPLE.values()))
    row = CATALOG[arm_id]
    built, failures = bfv.build_all({arm_id: row["insert_dna"]}, CATALOG)
    assert not failures
    bfv.write_outputs(built, tmp_path)
    fasta = (tmp_path / "l1_order_full_vectors.fasta").read_text()
    assert fasta.startswith(f">p0076_{arm_id} {row['vector_bp']} bp circular")
    assert (tmp_path / "genbank" / f"p0076_{arm_id}.gb").is_file()
    manifest = (tmp_path / "l1_order_full_vectors_manifest.tsv").read_text().splitlines()
    assert manifest[0].split("\t") == list(bfv.MANIFEST_COLUMNS)
    assert len(manifest) == 2


def test_maps_carry_the_example_annotation():
    """Same readout labels and one translated tagged CDS as l1_example_AXL_ires_puro.gb."""
    for rung, arm_id in SAMPLE.items():
        row = CATALOG[arm_id]
        plasmid, problems = bfv.build_one(arm_id, row["insert_dna"], row)
        assert not problems, f"{rung} {arm_id}: {problems}"
        labels = [f.qualifiers.get("label", [""])[0] for f in plasmid.record.features]
        for want in (
            "T7 promoter (readout)",
            "5' handle (JT832)",
            "barcode (20 nt)",
            "padlock construct (Feldman, 17 nt)",
            "RT site (Feldman, T9A)",
        ):
            assert labels.count(want) == 1, f"{arm_id}: {want}"
        cds = [
            f
            for f in plasmid.record.features
            if f.type == "CDS"
            and f.qualifiers["label"][0].startswith(f"{row['gene_symbol']} (tagged")
        ]
        assert len(cds) == 1
        protein = row["tagged_protein_aa"].strip().rstrip("*")
        assert cds[0].qualifiers["translation"] == [protein]


def test_axl_map_has_the_example_feature_set():
    example = SeqIO.read(Path(bfv.HERE) / "l1_example_AXL_ires_puro.gb", "genbank")
    arm_id = next(a for a, r in CATALOG.items() if r["gene_symbol"] == "AXL")
    row = CATALOG[arm_id]
    plasmid, problems = bfv.build_one(arm_id, row["insert_dna"], row)
    assert not problems

    def feats(rec):
        return sorted((f.type, f.qualifiers.get("label", [""])[0]) for f in rec.features)

    assert feats(plasmid.record) == feats(example)
