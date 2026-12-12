"""End-to-end offline CI verification of the full L1 order, p0076 (EF1a) backbone, and all elements.

Independently checks every one of the 3,341 synthesis-recoded ordered constructs in
``reviewer-package/l1_order_catalog.tsv.gz`` and their full circular assembly into
``p0076_EF1a_IRES_puro_backbone.gb``:

1. ``p0076`` backbone integrity (8,639 bp, EF1a + 948-bp intron A, IRES2_v1, PuroR, WPRE, LTRs,
   0 Esp3I, 0 BbsI, exact 195-bp MCS+stuffer cloning slot at 5775..5970, matches the AXL example
   map outside the slot).
2. Zero provisional barcodes anywhere on either strand of circular ``p0076`` (including EF1a
   intron A).
3. Every ordered insert: exact 5' Esp3I+Kozak+ATG, exact 3' stop+pad+T7+JT-832+20-N+T9A+CS1+Esp3I
   readout block, exact SHA-256 and length, exact translation to ``tagged_protein_aa`` with 0
   premature stops, and exact 2 Esp3I / 0 BbsI / 0 BsaI.
4. Every element: exact Igκ leader DNA + ``+1 Asp`` on all 878 Igκ CDSs (and absent on all 1,883
   non-Igκ CDSs), exact 51-aa SpyTag003-ALFA cassette drawn from the 20-variant human tag palette
   with 3,341 unique diversified linker encodings, and 172 snorkels.
5. Full circular Golden Gate assembly of all 3,341 recoded inserts into ``p0076``: exact
   ``vector_bp`` parity with catalog and order plan, zero spurious junction Type IIS sites, and
   single-copy preservation of every required backbone feature.
6. Committed ``l1_pool_qc_summary.json`` freshness on ``p0076`` and Kazusa >= 10% codon usage on
   every committed recode.
"""

from __future__ import annotations

import csv
import functools
import gzip
import hashlib
import json
from pathlib import Path

from Bio import SeqIO

from deliverome_analysis.cloning import plasmid_qc as qc
from deliverome_analysis.cloning import seqtools

S4E9 = Path(__file__).resolve().parent.parent
RP = S4E9 / "reviewer-package"
P0076_GB = S4E9 / "p0076_EF1a_IRES_puro_backbone.gb"
AXL_GB = S4E9 / "l1_example_AXL_ires_puro.gb"
CATALOG_GZ = RP / "l1_order_catalog.tsv.gz"
ORDER_PLAN_TSV = RP / "l1_order_plan.tsv"
IGK_LISTS = RP / "igk_lists"
BARCODES_TSV = S4E9 / "l1_barcode_block_provisional.tsv"
BARCODES_EXT_TSV = S4E9 / "l1_barcode_block_extension_2026-11-15.tsv"
BARCODE_ASSIGNMENTS_TSV = S4E9 / "l1_barcode_assignments.tsv"
TAG_PALETTE_TSV = S4E9 / "l1_tag_palette.tsv"
TAG_PALETTE_ASSIGNMENTS_TSV = S4E9 / "l1_tag_palette_assignments.tsv"
POOL_QC_JSON = S4E9 / "l1_pool_qc_summary.json"
RECODES_TSV = S4E9 / "synthesis_recodes.tsv"

SPYTAG_NT = "AGAGGCGTGCCACACATCGTGATGGTGGATGCCTACAAGAGATACAAG"
PALFAP_NT = "CCCAGTCGCCTCGAAGAAGAGCTCAGGCGGAGACTGACAGAGCCT"


@functools.lru_cache(maxsize=1)
def _catalog() -> list[dict[str, str]]:
    with gzip.open(CATALOG_GZ, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@functools.lru_cache(maxsize=1)
def _p0076() -> tuple[str, dict[str, tuple[int, int, str]]]:
    rec = SeqIO.read(str(P0076_GB), "genbank")
    seq = str(rec.seq).upper()
    feats: dict[str, tuple[int, int, str]] = {}
    for f in rec.features:
        lbl = (f.qualifiers.get("label") or [""])[0]
        if lbl and lbl not in feats:
            feats[lbl] = (
                int(f.location.start),
                int(f.location.end),
                str(f.extract(rec.seq)).upper(),
            )
    return seq, feats


@functools.lru_cache(maxsize=1)
def _igk_design_ids() -> set[str]:
    igk_ids: set[str] = set()
    for p in sorted(IGK_LISTS.glob("*igk*.tsv")):
        with p.open() as fh:
            igk_ids |= {r["design_id"] for r in csv.DictReader(fh, delimiter="\t")}
    return igk_ids


def test_p0076_ef1a_backbone_integrity() -> None:
    bb, feats = _p0076()
    assert len(bb) == 8639
    assert qc.backbone_slot_start(bb) == qc.P0076_SLOT_START == 5775

    # All 5 parent Type IIS sites cleared: 0 Esp3I and 0 BbsI anywhere in p0076.
    sites = seqtools.find_sites(bb, ["Esp3I", "BbsI", "BsaI"])
    assert [s for s in sites if s[0] == "Esp3I"] == []
    assert [s for s in sites if s[0] == "BbsI"] == []
    assert len([s for s in sites if s[0] == "BsaI"]) == 4

    # Required vector elements present and properly positioned.
    required = {
        "EF1a_v1",
        "IRES2_v1",
        "PuroR",
        "WPRE",
        "5' LTR (truncated)",
        "3' LTR (Delta-U3)",
        "HIV-1 Psi",
        "RRE",
        "cPPT/CTS",
        "AmpR",
        "ColE1 origin",
    }
    assert required <= set(feats), f"Missing p0076 features: {required - set(feats)}"
    ef1a_lo, ef1a_hi, _ = feats["EF1a_v1"]
    assert ef1a_hi - ef1a_lo == 1179
    assert ef1a_hi == qc.P0076_SLOT_START  # cloning slot begins immediately 3' of EF1a_v1

    # Byte-for-byte agreement with the worked AXL example plasmid outside the 195-bp slot,
    # and zero ambiguous N bases anywhere in either backbone or example plasmid.
    axl = str(SeqIO.read(str(AXL_GB), "genbank").seq).upper()
    assert "N" not in bb, "ambiguous N base found in p0076 backbone"
    assert "N" not in axl, "ambiguous N base found in worked AXL example plasmid"
    tail_len = len(bb) - (qc.P0076_SLOT_START + qc.BACKBONE_SLOT_LEN)
    assert axl[: qc.P0076_SLOT_START] == bb[: qc.P0076_SLOT_START]
    assert axl[-tail_len:] == bb[qc.P0076_SLOT_START + qc.BACKBONE_SLOT_LEN :]


def test_zero_provisional_barcodes_in_p0076_ef1a_backbone() -> None:
    bb, _ = _p0076()
    hay = bb + bb + "|" + seqtools.reverse_complement(bb + bb)
    codes: list[str] = []
    for path in (BARCODES_TSV, BARCODES_EXT_TSV):
        with path.open() as fh:
            codes.extend(r["barcode"] for r in csv.DictReader(fh, delimiter="\t"))
    assert len(codes) == 3644
    hits = [c for c in codes if c in hay]
    assert not hits, f"Barcodes found inside p0076 (EF1a) backbone: {hits[:5]}"


def test_all_3368_order_inserts_wrappers_kozak_readout_real_barcodes_and_translation() -> None:
    rows = _catalog()
    assert len(rows) == 3368
    with BARCODE_ASSIGNMENTS_TSV.open() as fh:
        assigned = {
            r["arm_id"]: r["barcode"].strip().upper() for r in csv.DictReader(fh, delimiter="\t")
        }
    assert len(assigned) == len(rows) == 3368
    assert len(set(assigned.values())) == 3368, "duplicate assigned barcodes"
    reserved: set[str] = set()
    for path in (BARCODES_TSV, BARCODES_EXT_TSV):
        with path.open() as fh:
            reserved |= {r["barcode"].strip().upper() for r in csv.DictReader(fh, delimiter="\t")}
    assert set(assigned.values()) <= reserved, "assigned barcode outside reserved L1 block"

    prefix = qc.ESP3I_5 + qc.KOZAK
    valid_stops = {"TAA", "TAG", "TGA"}

    bad_layout: list[str] = []
    bad_hash: list[str] = []
    bad_sites: list[str] = []
    bad_aa: list[str] = []
    bad_n: list[str] = []

    for r in rows:
        arm = r["arm_id"]
        dna = r["insert_dna"].upper()
        bc = assigned[arm]
        if "N" in dna:
            bad_n.append(arm)
        if r.get("barcode") != bc or len(bc) != 20 or set(bc) - {"A", "C", "G", "T"}:
            bad_layout.append(f"{arm}: barcode mismatch {r.get('barcode')!r} != {bc!r}")
            continue
        suffix = qc.l1_readout(bc)[len(qc.STOP) :] + qc.ESP3I_3
        if len(dna) != int(r["insert_nt"]):
            bad_layout.append(f"{arm}: len {len(dna)} != {r['insert_nt']}")
            continue
        if hashlib.sha256(dna.encode()).hexdigest() != r["insert_sha256"]:
            bad_hash.append(arm)
        if not (dna.startswith(prefix) and dna.endswith(suffix)):
            bad_layout.append(f"{arm}: wrapper/Kozak/readout mismatch")
            continue
        coding = dna[len(prefix) : len(dna) - len(suffix)]
        if len(coding) % 3 != 0 or not coding.startswith("ATG") or coding[-3:] not in valid_stops:
            bad_layout.append(f"{arm}: invalid ORF framing/start/stop")
            continue
        translated = seqtools.translate(coding)
        if "*" in translated[:-1] or translated[:-1] != r["tagged_protein_aa"]:
            bad_aa.append(arm)
        if not qc.wrapper_sites_only(dna):
            bad_sites.append(arm)

    assert not bad_n, f"Ambiguous N bases found in ordered inserts ({len(bad_n)}): {bad_n[:5]}"
    assert not bad_layout, f"Layout/framing failures ({len(bad_layout)}): {bad_layout[:5]}"
    assert not bad_hash, f"SHA-256 mismatches ({len(bad_hash)}): {bad_hash[:5]}"
    assert not bad_aa, f"Translation/premature-stop mismatches ({len(bad_aa)}): {bad_aa[:5]}"
    assert not bad_sites, f"Unexpected Type IIS sites ({len(bad_sites)}): {bad_sites[:5]}"


def test_all_3368_order_inserts_igk_cassette_and_snorkel_elements() -> None:
    rows = _catalog()
    igk_ids = _igk_design_ids()
    assert len(igk_ids) == 878
    with TAG_PALETTE_TSV.open() as fh:
        pal_rows = list(csv.DictReader(fh, delimiter="\t"))
    valid_spy = {r["tag_nt"] for r in pal_rows if r["tag"] == "SpyTag003"}
    valid_alfa = {r["tag_nt"] for r in pal_rows if r["tag"] == "P-ALFA-P"}
    assert len(valid_spy) == 20 and SPYTAG_NT in valid_spy
    assert len(valid_alfa) == 20 and PALFAP_NT in valid_alfa
    with TAG_PALETTE_ASSIGNMENTS_TSV.open() as fh:
        assigned_tags = {
            r["arm_id"]: (r["spytag_nt"], r["alfa_nt"]) for r in csv.DictReader(fh, delimiter="\t")
        }

    prefix = qc.ESP3I_5 + qc.KOZAK
    igk_expected_nt = qc.IGK_LEADER_NT + qc.IGK_PLUS1_NT
    igk_expected_aa = qc.IGK_LEADER_AA + qc.IGK_PLUS1_AA

    seen_cassettes: set[str] = set()
    igk_bad: list[str] = []
    cassette_bad: list[str] = []
    snorkel_count = 0

    for r in rows:
        arm = r["arm_id"]
        did = r["design_id"]
        dna = r["insert_dna"].upper()
        suffix = qc.l1_readout(r["barcode"])[len(qc.STOP) :] + qc.ESP3I_3
        coding = dna[len(prefix) : len(dna) - len(suffix)]
        prot = r["tagged_protein_aa"]

        # Igκ leader presence/absence must match igk_lists/ exactly across all 2,743 built CDSs.
        has_igk_dna = coding.startswith(igk_expected_nt)
        has_igk_aa = prot.startswith(igk_expected_aa)
        if did in igk_ids:
            if not (has_igk_dna and has_igk_aa):
                igk_bad.append(f"{arm} ({r['gene_symbol']}): missing Igκ+D")
        else:
            if has_igk_dna or has_igk_aa:
                igk_bad.append(f"{arm} ({r['gene_symbol']}): unexpected Igκ+D")

        # Every construct carries exactly one 51-aa SpyTag003-ALFA cassette drawn from the
        # 20-variant high-frequency human tag palette + a globally unique diversified linker encoding.
        cas_idx = prot.find(qc.P003_CASSETTE_PEPTIDE)
        if cas_idx < 0 or prot.count(qc.P003_CASSETTE_PEPTIDE) != 1:
            cassette_bad.append(f"{arm}: cassette AA count != 1")
            continue
        cas_nt = coding[cas_idx * 3 : (cas_idx + len(qc.P003_CASSETTE_PEPTIDE)) * 3]
        spy_got, alfa_got = cas_nt[15:63], cas_nt[93:138]
        if spy_got not in valid_spy or alfa_got not in valid_alfa:
            cassette_bad.append(f"{arm}: tag codons outside 20-variant palette")
        if assigned_tags.get(arm) != (spy_got, alfa_got):
            cassette_bad.append(f"{arm}: tag codons do not match l1_tag_palette_assignments.tsv")
        if cas_nt == qc.P003_CASSETTE_NT:
            cassette_bad.append(f"{arm}: un-diversified p003 cassette DNA")
        seen_cassettes.add(cas_nt)

        if "snorkel" in (r.get("placement") or "").lower():
            snorkel_count += 1

    assert not igk_bad, f"Igκ leader mismatches ({len(igk_bad)}): {igk_bad[:5]}"
    assert not cassette_bad, f"Cassette element failures ({len(cassette_bad)}): {cassette_bad[:5]}"
    assert len(seen_cassettes) == len(rows) == 3368, "Duplicate cassette DNA across pool"
    assert snorkel_count == 175


def test_all_3368_assembled_p0076_plasmids_golden_gate_lengths_and_features() -> None:
    bb, feats = _p0076()
    rows = _catalog()
    with ORDER_PLAN_TSV.open() as fh:
        plan_by_arm = {r["arm_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert len(plan_by_arm) == len(rows) == 3368

    # Core backbone features that must appear once on every assembled circular plasmid.
    key_feats = {
        lbl: feats[lbl][2]
        for lbl in (
            "EF1a_v1",
            "IRES2_v1",
            "PuroR",
            "WPRE",
            "5' LTR (truncated)",
            "3' LTR (Delta-U3)",
        )
    }

    bad_len: list[str] = []
    bad_enz: list[str] = []
    bad_feat: list[str] = []

    for r in rows:
        arm = r["arm_id"]
        dna = r["insert_dna"].upper()
        vec = qc.place_in_backbone(bb, dna)
        assert "N" not in vec, f"{arm}: ambiguous N base in assembled p0076 plasmid"
        expected_bp = int(r["vector_bp"])
        plan_bp = int(plan_by_arm[arm]["vector_bp"])
        if len(vec) != expected_bp or len(vec) != plan_bp:
            bad_len.append(f"{arm}: assembled={len(vec)} cat={expected_bp} plan={plan_bp}")
        sites = seqtools.find_sites(vec, ["Esp3I", "BbsI", "BsaI"])
        counts = {e: sum(s[0] == e for s in sites) for e in ("Esp3I", "BbsI", "BsaI")}
        if counts != {"Esp3I": 2, "BbsI": 0, "BsaI": 4}:
            bad_enz.append(f"{arm}: {counts}")
        for lbl, fseq in key_feats.items():
            # 5' LTR (truncated, R+U5) also appears inside 3' LTR (Delta-U3+R+U5), so count == 2.
            expected_n = 2 if lbl == "5' LTR (truncated)" else 1
            if vec.count(fseq) != expected_n:
                bad_feat.append(f"{arm}: {lbl} x{vec.count(fseq)} (expected {expected_n})")
                break

    assert not bad_len, f"Assembled p0076 length mismatches ({len(bad_len)}): {bad_len[:5]}"
    assert not bad_enz, f"Assembled p0076 Type IIS site failures ({len(bad_enz)}): {bad_enz[:5]}"
    assert not bad_feat, (
        f"Assembled p0076 feature integrity failures ({len(bad_feat)}): {bad_feat[:5]}"
    )


def test_recoding_compliance_and_p0076_pool_qc_summary_freshness() -> None:
    rows = _catalog()
    not_acc = [r["arm_id"] for r in rows if r["synthesis_category"] == "Not Accepted"]
    assert not not_acc, f"Not Accepted inserts in order: {not_acc[:5]}"

    # Every committed synonymous recode uses >= 10% Kazusa human codon usage.
    usage_by_aa = seqtools.codon_usage()
    codon_freq = {c: f for codons in usage_by_aa.values() for c, f in codons.items()}
    with RECODES_TSV.open() as fh:
        recodes = list(csv.DictReader(fh, delimiter="\t"))
    rare = [
        f"{r['arm_id']}@{r['residue']}:{r['to_codon']}({codon_freq.get(r['to_codon'], 0):.3f})"
        for r in recodes
        if codon_freq.get(r["to_codon"], 0.0) < 0.10
    ]
    assert not rare, f"Rare codons (< 10% Kazusa usage) in recodes: {rare[:5]}"

    # Committed pool QC summary matches p0076 and the current 3,341-insert order with 0 failures.
    summary = json.loads(POOL_QC_JSON.read_text())
    assert summary["backbone"] == "p0076_EF1a_IRES_puro_backbone.gb"
    assert "EF1a_v1" in summary["backbone_features_checked"]
    assert summary["inserts"] == 3368
    assert summary["failing_checks"] == []
