"""L1 library integrity: the tags are intact, and members do not share sequence unexplained.

Two failures these guard against are silent in the lab:

* **A modified tag.** SpyTag003 and ALFA are detected by SpyCatcher and the anti-ALFA
  nanobody; a single changed residue can lose the readout for a member, and it reads as a
  non-expressor. The L1 cassette keeps p003's tag codons (validated in cells) and recodes
  only the GGGGS linkers, so the tag DNA must also be p003's, byte for byte.
* **Shared sequence between members** (homology up to the barcode). A reverse-transcription
  template switch inside a shared stretch moves one member's barcode onto another's ORF.
  The cassette's linker encodings exist to keep C-terminal members under the 100-nt bar;
  members over it must be explained by their own ORFs (the 2026-10-13 decision accepts
  same-gene isoform/ortholog pairs) or be on the accepted list of different-gene families.

The offline tests read committed tables only (``l1_cassette_encodings.tsv``,
``l1_tag_paths.tsv``, ``l1_swap_risk.tsv``), so they run in CI. The live test recomputes
every member's shared tract from the designed CDS on S3 and skips without credentials.
"""

from __future__ import annotations

import csv
import itertools
import sys
from pathlib import Path

import pytest

from deliverome_analysis.cloning import seqtools

S4E9 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(S4E9))

from build_constructs import CASSETTE, CASSETTE_AA, L1_BEFORE_BARCODE  # noqa: E402

#: The published tag peptides, typed here rather than read from the code under test.
SPYTAG003 = "RGVPHIVMVDAYKRYK"
ALFA = "SRLEEELRRRLTE"
#: ALFA sits between two prolines (P-ALFA-P) that isolate its helix.
P_ALFA_P = "P" + ALFA + "P"
GATE = 100
#: Stop, pad, T7 promoter and 5' handle before every barcode: the L1 readout region (Becca,
#: 2026-11-22, build_constructs.l1_readout).
TAIL = L1_BEFORE_BARCODE
#: Two C-terminal members may share the constant tail plus at most 14 nt of the terminal
#: GGGGS block (the end rule: the whole 15-nt block is unique per member).
MAX_CASSETTE_SHARED = len(TAIL) + 14

#: Different genes whose ORFs share >100 nt of 3' coding sequence, accepted because the
#: shared stretch lies upstream of the cassette and no encoding can shorten it: clustered
#: protocadherins (shared constant exons) and close paralogs. A new gene here is a decision.
#: KIR2DS2/KIR2DS4 (125 nt) accepted by Becca on 2026-11-05 when KIR2DS4 joined L1 as
#: l1-p2740: a small share of the library, and swaps scale with abundance.
#: OR9G1/OR9G9 (102 nt, pushed over by the 20-nt T7 tail) and FCGR2A/FCGR2C (174 nt, intact
#: FCGR2C-ORF allele) accepted by Becca on 2026-11-23 (HLA-DRB1/HLA-DRB3 dropped with MHC-II).
ACCEPTED_DIFFERENT_GENE_HOMOLOGY = frozenset(
    {
        "CNTNAP3",
        "CNTNAP3B",
        "FCGR2A",
        "FCGR2C",
        "NPY4R",
        "NPY4R2",
        "OPN1LW",
        "OPN1MW",
        "OR2A4",
        "OR2A7",
        "OR2T29",
        "OR2T5",
        "OR4F17",
        "OR4F5",
        "OR8U1",
        "OR8U9",
        "OR9G1",
        "OR9G9",
        "RAET1L",
        "ULBP2",
        "KIR2DS2",
        "KIR2DS4",
    }
    | {f"PCDHA{n}" for n in (1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 13)}
    | {"PCDHAC1", "PCDHAC2"}
    | {f"PCDHGA{n}" for n in range(1, 13) if n != 3}
    | {f"PCDHGB{n}" for n in range(1, 8)}
    | {"PCDHGC3", "PCDHGC4", "PCDHGC5"}
)


def _tsv(name: str) -> list[dict]:
    with (S4E9 / name).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def encodings() -> list[dict]:
    return [r for r in _tsv("l1_cassette_encodings.tsv") if r["scheme"] == "linkers_only"]


@pytest.fixture(scope="module")
def swap() -> list[dict]:
    return _tsv("l1_swap_risk.tsv")


def _tag_spans() -> dict[str, tuple[int, int]]:
    """Nucleotide span of each tag in the cassette, from its position in the peptide."""
    spans = {}
    for name, pep in (("SpyTag003", SPYTAG003), ("P-ALFA-P", P_ALFA_P)):
        start = CASSETTE_AA.index(pep) * 3
        spans[name] = (start, start + 3 * len(pep))
    return spans


# --------------------------------------------------------------------- tags are intact


def test_the_cassette_peptide_carries_unmodified_spytag003_and_alfa():
    assert CASSETTE_AA == "GGGGS" + SPYTAG003 + "GGGGSGGGGS" + P_ALFA_P + "GGGGS"
    assert seqtools.translate(CASSETTE) == CASSETTE_AA


def test_every_issued_encoding_encodes_the_unmodified_cassette(encodings):
    assert encodings, "no linkers_only encodings found"
    bad = [
        r["candidate_id"]
        for r in encodings
        if seqtools.translate(r["cassette_nt"]) != CASSETTE_AA or r["cassette_aa"] != CASSETTE_AA
    ]
    assert not bad, f"cassette peptide changed for {bad[:5]}"


def test_every_issued_encoding_keeps_p003_tag_codons(encodings):
    spans = _tag_spans()
    bad = [
        (r["candidate_id"], tag)
        for r in encodings
        for tag, (a, b) in spans.items()
        if r["cassette_nt"][a:b] != CASSETTE[a:b]
    ]
    assert not bad, f"tag DNA differs from p003's codons: {bad[:5]}"


def test_every_c_terminal_member_has_exactly_one_issued_encoding(encodings):
    cterm = {r["candidate_id"] for r in _tsv("l1_tag_paths.tsv") if r["placement"] == "C-terminal"}
    issued = [r["candidate_id"] for r in encodings]
    assert len(issued) == len(set(issued)), "a member was issued two encodings"
    assert cterm <= set(issued), f"C-terminal members without an encoding: {cterm - set(issued)}"
    # An issued encoding stays with the member it was issued to, even once that member is
    # retired (it is never redrawn or handed on); every other holder must be retired.
    retired = {
        r["candidate_id"] for r in _tsv("candidate_manifest_tranches.tsv") if r["retired_reason"]
    }
    # A member that is no longer C-terminal after a reference fix keeps its encoding too
    # (l1_swap_risk.RELEASED, keyed by design id; TSPAN10 since 2026-11-12).
    import l1_swap_risk

    released = {
        r["candidate_id"]
        for r in _tsv("candidate_manifest_tranches.tsv")
        if (r.get("design_id") or r["candidate_id"]) in l1_swap_risk.RELEASED
    }
    # Snorkel members (l1_snorkel.py, internal rung) also end on the cassette before the barcode.
    snorkels = {
        r["candidate_id"]
        for r in _tsv("constructs_l1_cterm.tsv")
        if r["placement"].startswith("snorkel")
    }
    # Snorkel members dropped from the built list keep their batch-6 encoding, reserved
    # (21 whose snorkel arm failed its refold, plus SLC22A24 l1-p1884), derived from the committed
    # copies of the two pinned lists; test_snorkel_lists_match_s3 checks those against S3.
    import l1_snorkel

    reserved = {
        r["candidate_id"]
        for r in _tsv("l1_member_renumbering.tsv")
        if r["design_id"] in l1_snorkel.reserved_designs()
    }
    # Members whose protein changed (l1_arm_reissues.tsv, 2026-11-22) keep their old snorkel
    # arm's encoding issued and unused.
    superseded = {r["design_id"] for r in _tsv("l1_arm_reissues.tsv")}
    stray = set(issued) - cterm - retired - released - snorkels - reserved - superseded
    assert not stray, f"encodings held by members that are neither C-terminal nor retired: {stray}"


def test_no_issued_encoding_carries_a_type_iis_site(encodings):
    sites = seqtools.forbidden_patterns(("BbsI", "Esp3I", "BsaI"))
    bad = [r["candidate_id"] for r in encodings if any(p in r["cassette_nt"] for p in sites)]
    assert not bad, f"BbsI/Esp3I/BsaI site inside a cassette: {bad[:5]}"


# ------------------------------------------------------- homology between members


def test_cassette_encodings_share_at_most_the_tail_plus_14_nt(encodings):
    """Pairwise shared 3' end of cassette + constant tail, the stretch before the barcode."""
    ends = sorted((r["cassette_nt"] + TAIL)[::-1] for r in encodings)
    longest = 0
    for a, b in itertools.pairwise(ends):
        n = 0
        while n < min(len(a), len(b)) and a[n] == b[n]:
            n += 1
        longest = max(longest, n)
    assert longest <= MAX_CASSETTE_SHARED, f"two encodings share {longest} nt before the barcode"


def test_terminal_linker_blocks_are_unique(encodings):
    blocks = [r["cassette_nt"][-15:] for r in encodings]
    assert len(blocks) == len(set(blocks)), "two C-terminal members share a terminal GGGGS block"


def test_no_c_terminal_member_is_over_the_bar(swap):
    over = [
        (r["candidate_id"], r["tract_nt_linkers_only"])
        for r in swap
        if r["placement"] == "C-terminal" and int(r["tract_nt_linkers_only"]) > GATE
    ]
    assert not over, f"C-terminal members over {GATE} nt with the issued encodings: {over[:5]}"


def test_members_over_the_bar_are_same_gene_or_an_accepted_family(swap):
    gene = {r["candidate_id"]: r["gene_symbol"] for r in swap}
    unexplained = sorted(
        {
            (r["gene_symbol"], gene[r["partner_linkers_only"]])
            for r in swap
            if int(r["tract_nt_linkers_only"]) > GATE
            and r["gene_symbol"] != gene[r["partner_linkers_only"]]
            and not {r["gene_symbol"], gene[r["partner_linkers_only"]]}
            <= ACCEPTED_DIFFERENT_GENE_HOMOLOGY
        }
    )
    assert not unexplained, (
        f"different genes share >{GATE} nt before the barcode and are not on the accepted "
        f"list: {unexplained[:5]}"
    )


def test_every_active_member_was_measured(swap):
    placed = {r["candidate_id"] for r in _tsv("l1_tag_paths.tsv")}
    assert {r["candidate_id"] for r in swap} == placed


# ------------------------------------------------- live: recompute from the designed CDS


def _credentials() -> bool:
    from deliverome_analysis.core import s3

    return s3.credentials_available()


def test_snorkel_lists_are_committed_at_their_pinned_hashes():
    import hashlib

    import l1_snorkel

    for key, sha in (
        (l1_snorkel.DESIGNS_KEY, l1_snorkel.DESIGNS_SHA256),
        (l1_snorkel.ISSUED_KEY, l1_snorkel.ISSUED_SHA256),
    ):
        path = l1_snorkel.committed_copy(key)
        assert path.exists(), f"{key}: no committed copy"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, f"{key}: copy differs from pin"
    # Every member that was ever a built snorkel (the issued and pinned lists) holds an encoding;
    # those not built now are reserved: 23 with the final per-arm decisions (2026-11-15); 26 on
    # 2026-11-22: l1-p2421 and l1-p3149 retired, and TMEM134 (l1-p2171) redecided on its GTF MANE
    # Select protein, where its best region clears the median, so no snorkel; 38 later on
    # 2026-11-22: the v8_prodomino internal sites dropped 12 more of the ever-built snorkels;
    # 37 on 2026-11-30: PANX1 (l1-p1567) rescued back into L1 via matched own_ref ColabFold scoring;
    # 52 on 2026-12-02: S8E1 union snorkel rule moved 16 excess snorkels + C-out GABRA2 to decision=hold
    # (keeping their issued encodings reserved) while re-enabling 2 previously reserved snorkels;
    # 48 on 2026-12-02: Clause-3 homomer-constrained snorkel backup re-enabled 4 previously reserved snorkels;
    # 46 on 2026-12-05 (pre-freeze-i4): held rescues promoted 2 previously reserved snorkels (l1-p1321 NRG2,
    # l1-p1552 P2RX5) back to built snorkels;
    # 47 on 2026-12-06 (pre-freeze-i5): r3 dossier review held redundant ATP1A1 snorkel l1-p0152-a5
    # (keeps passing loop a4 @316; issued snorkel encoding stays reserved).
    # 55 on 2026-12-09 (pre-freeze-i9): Option 2 dossier concern triage dropped 7 redundant snorkels
    # whose proteins keep clean passing loop arms; their issued snorkel encodings stay reserved.
    assert len(l1_snorkel.reserved_designs()) == 55


@pytest.mark.skipif(not _credentials(), reason="needs S3 for the pinned snorkel lists")
def test_snorkel_lists_match_s3():
    import hashlib

    import l1_snorkel

    from deliverome_analysis.core.s3 import processed

    for key, sha in (
        (l1_snorkel.DESIGNS_KEY, l1_snorkel.DESIGNS_SHA256),
        (l1_snorkel.ISSUED_KEY, l1_snorkel.ISSUED_SHA256),
    ):
        assert hashlib.sha256(Path(processed.download(key)).read_bytes()).hexdigest() == sha


@pytest.mark.skipif(not _credentials(), reason="needs S3 for the designed CDS")
def test_shared_tracts_recomputed_from_designed_cds_match_the_record(swap):
    import l1_swap_risk as sr

    members, unplaced = sr.load_members()
    assert not unplaced
    enc = {r["candidate_id"]: r["cassette_nt"] for r in _tsv("l1_cassette_encodings.tsv")}
    upstream = [m["body"] + (enc[m["id"]] if m["cterm"] else "") + TAIL for m in members]
    worst, _, _ = sr.worst_partner(upstream)
    recorded = {r["candidate_id"]: int(r["tract_nt_linkers_only"]) for r in swap}
    differ = [m["id"] for m, w in zip(members, worst, strict=True) if recorded[m["id"]] != w]
    assert not differ, f"shared tracts differ from l1_swap_risk.tsv for {differ[:5]}"


@pytest.mark.skipif(not _credentials(), reason="needs S3 for the p003 map")
def test_the_cassette_constant_is_p003s_own_dna(tmp_path):
    """The codons every L1 tag keeps are the ones in the built, validated p003 plasmid."""
    from Bio import SeqIO

    from deliverome_analysis.core.s3 import processed

    path = processed.download("constructs/ordered/p003.gb", tmp_path / "p003.gb")
    p003 = str(SeqIO.read(path, "genbank").seq).upper()
    assert CASSETTE in p003, "the cassette's DNA is not in the p003 map"


# ------------------------------------------------- built C-terminal arms (offline, from git)


def _arms() -> dict[str, str]:
    """Inserts keyed by member id. Snorkel records lead with their arm_id (one per member)."""
    member_of = {
        r["arm_id"]: r["candidate_id"] for r in _tsv("constructs_l1_cterm.tsv") if r.get("arm_id")
    }
    out, name = {}, None
    for line in (S4E9 / "constructs_l1_cterm.fasta").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split("|")[0]
            name = member_of.get(name, name)
            out[name] = ""
        else:
            out[name] += line.strip()
    return out


def test_every_c_terminal_member_has_one_arm_and_relocations_are_the_held_ones():
    review = {r["candidate_id"]: r for r in _tsv("l1_cterm_review.tsv")}
    cterm = {r["candidate_id"] for r in _tsv("l1_tag_paths.tsv") if r["placement"] == "C-terminal"}
    assert set(review) == cterm
    arms = _arms()
    table = {r["candidate_id"]: r for r in _tsv("constructs_l1_cterm.tsv")}
    assert set(table) == set(arms)
    # Every member the review builds is a C-terminal arm; a held member is built only at a
    # decided internal position (build_l1_cterm_arms.RELOCATED), never at its C-terminus.
    built = {c for c, r in review.items() if r["cterm_tag"] == "kept"}
    assert {c for c, r in table.items() if r["placement"] == "C-terminal"} <= built
    relocated = {c for c, r in table.items() if r["placement"] == "internal, before furin site"}
    import build_l1_cterm_arms as cterm_arms

    assert relocated <= set(cterm_arms.RELOCATED)
    # A refold move (build_l1_cterm_arms.REFOLD_MOVES) puts the cassette at the member's stalk
    # site; every one carries its attribution.
    for c, r in table.items():
        if r["placement"] == "internal, stalk (refold)":
            assert r["cassette_after_residue"] == review[c]["stalk_site_after"], c
            assert r["decided_by"] and r["implemented_by"] and r["reason"], c
    # Snorkel arms (l1_snorkel.py) are internal-rung members, never C-terminal-rung ones.
    snorkels = {c for c, r in table.items() if r["placement"].startswith("snorkel")}
    internal = {r["candidate_id"] for r in _tsv("l1_tag_paths.tsv") if r["placement"] == "internal"}
    assert snorkels <= internal
    # Every C-terminal member is built, except members the rules hold
    # (build_l1_cterm_arms.dispositions; tests/test_l1_cterm_dispositions.py checks each one).
    import build_l1_cterm_arms

    dispositions = build_l1_cterm_arms.dispositions()
    held = {
        c
        for c, r in review.items()
        if dispositions[r["design_id"]].action == build_l1_cterm_arms.HOLD
    }
    assert set(table) == (cterm - held) | snorkels


def test_every_arm_carries_the_issued_cassette_once_and_one_stop():
    from build_constructs import KOZAK

    enc = {r["candidate_id"]: r["cassette_nt"] for r in _tsv("l1_cassette_encodings.tsv")}
    table = {r["candidate_id"]: r for r in _tsv("constructs_l1_cterm.tsv")}
    bad = []
    for cid, insert in _arms().items():
        orf_start = insert.index(KOZAK) + len(KOZAK)
        stop = insert.index(TAIL, orf_start)
        coding = insert[orf_start : stop + 3]
        protein = seqtools.translate(coding)
        after = int(table[cid]["cassette_after_residue"])
        ok = (
            protein.startswith("M")
            and protein.count("*") == 1
            and protein.endswith("*")
            and protein[after : after + len(CASSETTE_AA)] == CASSETTE_AA
            and coding[3 * after : 3 * after + len(enc[cid])] == enc[cid]
            and len(protein) - 1 == int(table[cid]["protein_aa"])
        )
        if table[cid]["placement"] == "C-terminal":
            ok = ok and protein.endswith(CASSETTE_AA + "*")
        if not ok:
            bad.append(cid)
    assert not bad, f"arms whose protein is not native[:n] + cassette + native[n:]: {bad[:5]}"


def test_no_arm_carries_a_type_iis_site_beyond_its_two_wrapper_esp3i():
    bad = {}
    for cid, insert in _arms().items():
        sites = seqtools.find_sites(insert, ["BbsI", "Esp3I", "BsaI"])
        if len(sites) != 2 or any(s[0] != "Esp3I" for s in sites):
            bad[cid] = sites
    assert not bad, f"unexpected Type IIS sites: {list(bad.items())[:3]}"
