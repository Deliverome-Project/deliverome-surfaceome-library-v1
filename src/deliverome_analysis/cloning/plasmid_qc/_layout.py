"""Plasmid layout constants, insert wrappers, Spec/Finding models, and circular helpers."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

from deliverome_analysis.cloning import seqtools

#: The three enzymes every Deliverome ORF is domesticated against. BbsI assembles,
#: Esp3I shuttles, BsaI was never cleared from the backbone.
ASSEMBLY_ENZYMES = ("BbsI", "BsaI")
SHUTTLE_ENZYME = "Esp3I"

KOZAK = "GACCGGTTCTAGAGCCGCCACC"
STOP = "TAA"
SPACER = "CC"
FWD_PRIMER = "AGTCGTTAGCTGCCGTTCC"
REV_PRIMER = "GGATCTGGACCCTTTGGGCAAGCACACGTC"
CS1 = "GCTTTAAGGCCGGTCCTAGCAA"
BARCODE_LEN = 20
#: Bases allowed between the backbone arc and its tail without being the stuffer: the
#: Esp3I site and overhang flanking the insert. Measured at 15 bp on this panel.
MAX_SHUTTLE_SCAR = 40

#: Labels every ordered map must carry. A map whose features are missing or mislabelled
#: misleads whoever opens it, and annotation is the part nobody re-derives.
REQUIRED_FEATURES = (
    "Kozak (AgeI-XbaI)",
    "stop",
    "pad",
    "5' handle",
    "barcode",
    "gap + RT site",
    "10x Capture Sequence 1",
    "EFS_v1",
    "IRES2_v1",
    "PuroR",
    "WPRE",
)

#: The reference cassette encoding carried by p003. A construct that still has it has not
#: been through diversify_cassettes.py, which is the state that puts the same 177 nt in
#: every member and makes the barcode a template-switch substrate for every pair at once.
P003_CASSETTE_PEPTIDE = "GGGGSRGVPHIVMVDAYKRYKGGGGSGGGGSPSRLEEELRRRLTEPGGGGS"
LOOP_CASSETTE_PEPTIDE = "GSPSRLEEELRRRLTEPGS"

#: p003's own DNA for that cassette: the encoding validated in cells, and the one every L1
#: arm started from (``build_constructs.CASSETTE`` in s4e9; its test pins the two equal and
#: checks this DNA is in the p003 map). Two uses: its SpyTag003 and P-ALFA-P codons are the
#: ones an L1 arm must keep, and its GGGGS linker codons are the ones it must NOT keep, since
#: one encoding shared across a pool is an identical 153-nt stretch in every member.
P003_CASSETTE_NT = (
    "GGAGGAGGAGGCAGC"
    "AGAGGCGTGCCACACATCGTGATGGTGGATGCCTACAAGAGATACAAG"
    "GGAGGAGGCGGCTCTGGAGGAGGAGGCAGC"
    "CCC"
    "AGTCGCCTCGAAGAAGAGCTCAGGCGGAGACTGACAGAG"
    "CCT"
    "GGAGGAGGAGGCAGC"
)
#: The two tags inside the cassette. Their DNA is what the readout binds and what was shown to
#: display, so it is held on p003's codons; everything else in the cassette is linker.
TAG_PEPTIDES: dict[str, str] = {"SpyTag003": "RGVPHIVMVDAYKRYK", "P-ALFA-P": "PSRLEEELRRRLTEP"}

#: Murine Ig kappa-chain V-J2-C signal peptide (20 aa / 60 nt ending GGT) plus the +1 Asp
#: every published Igk vector keeps (Thermo pSecTag2/Hygro; Addgene 219810, 259743, 259744).
IGK_LEADER_NT = "ATGGAGACAGACACACTCCTGCTATGGGTACTGCTGCTCTGGGTTCCAGGTTCCACTGGT"
IGK_LEADER_AA = "METDTLLLWVLLLWVPGSTG"
IGK_PLUS1_NT = "GAC"
IGK_PLUS1_AA = "D"

# --- The insert wrapper ------------------------------------------------------------------- #
# Every insert is ``ESP3I_5 | KOZAK | coding (with its stop) | readout | ESP3I_3``. An L1 rung
# insert carries the L1 readout region (:func:`l1_readout`, :func:`wrap_insert`); every plasmid
# ordered before L1, and the L1 rescue arms, carry the p003 readout ``SPACER | FWD_PRIMER |
# barcode | REV_PRIMER | CS1`` (:func:`wrap_p003_insert`, ``P003_STOP_TO_BARCODE``). The rung
# builders, the pool QC and the synthesis checks all assemble or parse these layouts, so they
# are defined once, here.
#
# L1 readout region, adopted 2026-11-22 (Becca: "let's just leave the backbone as is but then
# add the t7 and the feldman flank"). The p003 constants above stay as they are: they describe
# the layout that every plasmid ordered before L1 carries, and the map audits check against
# them. L1 inserts are assembled with ``l1_readout`` instead:
#
#   STOP · SPACER · T7_PROMOTER · FWD_PRIMER (JT832) · barcode · FELDMAN_3PRIME · CS1
#
# * T7_PROMOTER: T7 class III promoter, -17 to +3, forward, so in fixed cells T7 transcribes
#   sense RNA across the handle, barcode and readout region that Feldman's RT primer and padlock
#   read unchanged (in situ T7 transcription before RT, as in PerturbView, Kudo et al. 2025,
#   doi:10.1038/s41587-024-02391-0). It lengthens the sequence every insert shares before its
#   barcode by 20 nt, which the pooled swap model prices (s4e9 swap_t7_scenario.py).
# * FELDMAN_3PRIME: replaces the 10-nt gap + RT site with Feldman's 17-nt padlock construct
#   from lentiGuide-BC (Addgene #127168) followed by his RT site with T->A at position 9, which
#   removes a GTAAG splice donor and a hairpin (reviewer brief, section 9). Same as
#   s4e9 reserve_barcodes.FELDMAN_T9A_3PRIME, which every L1 barcode was screened against.
# The insert still ends at CS1, so the Esp3I junction and the destination backbone are unchanged.
T7_PROMOTER = "TAATACGACTCACTATAGGG"
FELDMAN_3PRIME = "ACTGGCTATTCATTCGC" + "CCTTTGGGAAAGCACACGTC"

#: The Esp3I sites that keep every insert excisable for shuttling, read off p0039_AXL:
#: ``CGTCTC A|GACC...`` at the 5' end (the overhang is the Kozak's own first four bases) and
#: ``...AAAG|A GAGACG`` at the 3' end (bottom strand; the last bases of 10x CS1 + the AG pad).
#: p0039 carries no Esp3I of its own.
ESP3I_5 = "CGTCTCA"
ESP3I_3 = "AGA" + "GAGACG"
#: The barcode position in a designed insert, before a barcode is assigned.
BARCODE_SLOT = "N" * BARCODE_LEN
#: 0-based offset of the coding sequence's first base (the ATG) in a wrapped insert.
CODING_START = len(ESP3I_5) + len(KOZAK)
#: The two constant halves of ``l1_readout`` either side of the barcode, for code that reads an
#: L1 insert's 3' end (seam contexts, swap-risk tails, annotation, QC).
L1_BEFORE_BARCODE = STOP + SPACER + T7_PROMOTER + FWD_PRIMER
L1_AFTER_BARCODE = FELDMAN_3PRIME + CS1
#: The 44 nt before the barcode of every L1 insert that ends on the cassette (a C-terminal
#: arm): the stop codon, the pad, the T7 promoter and the 5' handle. Arms that keep a native
#: C-terminus end on their own stop codon instead, followed by the same pad, T7 and handle.
STOP_TO_BARCODE = L1_BEFORE_BARCODE
#: The 24 nt before the barcode in the p003 layout (stop, pad, 5' handle), for pre-L1 maps.
P003_STOP_TO_BARCODE = STOP + SPACER + FWD_PRIMER
#: Where the wrapped insert replaces the empty backbone's MCS + stuffer (MCS 28 + stuffer 167 = 195 bp):
#: 0-based start immediately 3' of EFS in p0039 (4808) and immediately 3' of EF1a_v1 in p0076 (5775).
BACKBONE_SLOT_START = 4808
P0076_SLOT_START = 5775
BACKBONE_SLOT_LEN = 195
BACKBONE_SLOT_PREFIX = "TTACCGGTTTTCTAGATTGC"
BACKBONE_SLOT_SUFFIX = "AATTAAAAATGAATATATAG"
#: The enzymes every ORF is domesticated against, in the order the builders search them.
DOMESTICATION_ENZYMES: tuple[str, ...] = ("BbsI", SHUTTLE_ENZYME, "BsaI")


def l1_readout(barcode: str) -> str:
    """Everything an L1 insert carries after its stop codon, for one barcode."""
    assert len(barcode) == BARCODE_LEN, "barcodes are 20 nt"
    return STOP + SPACER + T7_PROMOTER + FWD_PRIMER + barcode + FELDMAN_3PRIME + CS1


assert l1_readout(BARCODE_SLOT) == L1_BEFORE_BARCODE + BARCODE_SLOT + L1_AFTER_BARCODE


def wrap_insert(coding: str, barcode: str = BARCODE_SLOT) -> str:
    """The ordered L1 insert around ``coding``, which must already end in its stop codon."""
    return ESP3I_5 + KOZAK + coding + l1_readout(barcode)[len(STOP) :] + ESP3I_3


def wrap_p003_insert(coding: str, barcode: str = BARCODE_SLOT) -> str:
    """The insert around ``coding`` in the p003 readout layout (``coding`` ends in its stop).

    The layout every plasmid ordered before L1 carries; the L1 rescue arms keep it.
    """
    return ESP3I_5 + KOZAK + coding + SPACER + FWD_PRIMER + barcode + REV_PRIMER + CS1 + ESP3I_3


def wrapper_sites_only(insert: str, enzymes: tuple[str, ...] = DOMESTICATION_ENZYMES) -> bool:
    """True when the only Type IIS sites in ``insert`` are the wrapper's two Esp3I."""
    sites = seqtools.find_sites(insert, list(enzymes))
    return len(sites) == 2 and all(s[0] == SHUTTLE_ENZYME for s in sites)


def backbone_slot_start(backbone: str) -> int:
    """0-based start of the 195-bp MCS + stuffer cloning slot in ``p0076`` (5775) or ``p0039`` (4808)."""
    upper = backbone.upper()
    idx = upper.find(BACKBONE_SLOT_PREFIX)
    if (
        idx >= 0
        and idx + BACKBONE_SLOT_LEN <= len(upper)
        and upper[idx + BACKBONE_SLOT_LEN - len(BACKBONE_SLOT_SUFFIX) : idx + BACKBONE_SLOT_LEN]
        == BACKBONE_SLOT_SUFFIX
    ):
        return idx
    return BACKBONE_SLOT_START


def place_in_backbone(backbone: str, insert: str) -> str:
    """The finished plasmid: ``insert`` in place of the empty backbone's MCS + stuffer slot."""
    slot = backbone_slot_start(backbone)
    return backbone[:slot] + insert + backbone[slot + BACKBONE_SLOT_LEN :]


def check_inserts_in_backbone(
    inserts: list[tuple[str, str]],
    backbone: str,
    enzymes: tuple[str, ...] = DOMESTICATION_ENZYMES,
) -> int:
    """Verify each ``(label, insert)`` in ``backbone`` adds only the two wrapper Esp3I sites.

    Compares per-enzyme site counts rather than total count alone, so an extra BsaI/BbsI site
    cannot mask a missing Esp3I site. Returns the backbone's own site count.
    """
    enz_list = list(enzymes)
    bb_sites = seqtools.find_sites(backbone, enz_list)
    expected: dict[str, int] = {e: sum(s[0] == e for s in bb_sites) for e in enzymes}
    expected[SHUTTLE_ENZYME] = expected.get(SHUTTLE_ENZYME, 0) + 2
    for label, insert in inserts:
        vec = place_in_backbone(backbone, insert)
        sites = seqtools.find_sites(vec, enz_list)
        got = {e: sum(s[0] == e for s in sites) for e in enzymes}
        if got != expected:
            raise AssertionError(f"{label}: vector sites {got}, expected {expected}")
    return len(bb_sites)


def translate_insert(insert: str) -> str:
    """Protein of a linear wrapped insert, from the Kozak ATG to the first in-frame stop.

    The stop is not included. A codon outside the genetic code (an ``N``) reads as ``X``, so
    a barcode slot reached before any stop shows up in the protein rather than raising.
    Raises ``ValueError`` when the insert has no Kozak or no ATG right after it. For a
    circular plasmid use :func:`read_orf`.
    """
    k = insert.find(KOZAK)
    if k < 0:
        raise ValueError("insert carries no Kozak")
    start = k + len(KOZAK)
    if insert[start : start + 3] != "ATG":
        raise ValueError("insert does not start ATG after the Kozak")
    aa = []
    for i in range(start, len(insert) - 2, 3):
        c = seqtools.GENETIC_CODE.get(insert[i : i + 3], "X")
        if c == "*":
            break
        aa.append(c)
    return "".join(aa)


def p003_tag_codons() -> dict[int, str]:
    """``{cassette residue index: codon}`` for SpyTag003 and P-ALFA-P on p003's own DNA.

    The ``fixed_codons`` every per-arm cassette encoding is drawn with (Becca, 2026-10-29):
    the tags keep p003's validated codons and only the GGGGS linker blocks are recoded.
    """
    return seqtools.pin_codons(
        P003_CASSETTE_NT, P003_CASSETTE_PEPTIDE, tuple(TAG_PEPTIDES.values())
    )


def keeps_p003_tag_codons(cassette_nt: str) -> bool:
    """True when a 153-nt cassette encoding carries SpyTag003 and P-ALFA-P on p003's codons."""
    return all(cassette_nt[3 * i : 3 * i + 3] == c for i, c in p003_tag_codons().items())


#: Type IIS enzymes the assembly does not use but a downstream cloning step might. Reported as
#: warnings, never gated (recognition sites, top strand).
EXTRA_TYPE_IIS: dict[str, str] = {
    "AarI/PaqCI": "CACCTGC",  # isoschizomers: one site, reported once
    "BtgZI": "GCGATG",
    "SapI": "GCTCTTC",
}
#: Synthesis sanity limits, reported as warnings by :func:`check_synthesis_windows`. The GC
#: ceiling is the one the L1 order was made compliant with (s4e9 ``synthesis_compliance.GC50_MAX``,
#: Twist's 50-nt rule); the floor and the homopolymer limit are Twist's published ones.
SYNTHESIS_GC_WINDOW = 50
SYNTHESIS_GC_MIN = 0.25
SYNTHESIS_GC_MAX = 0.80
SYNTHESIS_MAX_HOMOPOLYMER = 7


@dataclass
class Finding:
    """One check's result. ``ok`` false is a reason not to order."""

    check: str
    ok: bool
    detail: str
    severity: str = "error"  # error | warning


@dataclass
class Spec:
    """What this plasmid is meant to be.

    Every field is optional so a partially specified plasmid still gets the checks its
    spec supports, and the ones it cannot support are reported as skipped rather than
    silently passing.
    """

    plasmid: str
    gene: str | None = None
    designed_insert: str | None = None
    backbone: str | None = None
    barcode: str | None = None
    cassette_nt: str | None = None
    cassette_peptide: str | None = None
    proteoforms: dict[str, str] = field(default_factory=dict)
    #: Per-residue DeepTMHMM **v1** topology of the encoded protein, in the ordered
    #: sequence's own numbering. Passed in rather than fetched: the checks stay pure and
    #: testable, and the caller already has it from
    #: ``deliverome_analysis.topology.for_sequence``. Empty means "not checked".
    topology: str | None = None
    #: True when the gene is GPI-anchored, so a protein with no TM helix is still held in
    #: the membrane. None means "unknown", which is reported rather than assumed either way.
    gpi_anchored: bool | None = None
    #: Native residue the cassette follows (``native[:n] + cassette + native[n:]``), i.e. the
    #: cassette's 0-based start in the encoded protein. None means "not checked".
    cassette_after_residue: int | None = None
    #: The whole tagged protein the ORF must encode, when known. None means "not checked".
    tagged_protein: str | None = None
    #: True only for p003 itself and its own arms: they are allowed to carry p003's shared
    #: cassette DNA. Every other plasmid fails ``linkers_not_shared`` if it does.
    reference_cassette_ok: bool = False
    #: Require SpyTag003 and P-ALFA-P to be on p003's codons (every L1 arm; Becca,
    #: 2026-10-29). Off by default because the 2026-10-07 panel recoded the tags too.
    require_p003_tag_codons: bool = False
    #: ``{label: sequence}`` of backbone features that must each occur exactly once in the
    #: finished plasmid (from the backbone's GenBank). Empty means "not checked".
    backbone_features: dict[str, str] = field(default_factory=dict)
    #: What follows the ORF's stop codon up to the barcode, and what follows the barcode. The
    #: defaults are the legacy readout (pad + 5' handle; gap + RT site). An L1 insert carries the
    #: L1 readout region instead (Becca, 2026-11-22: pad + T7 promoter + 5' handle; Feldman's
    #: padlock + RT site), so its spec names those (``L1_BEFORE_BARCODE``, ``FELDMAN_3PRIME``).
    after_stop: str = SPACER + FWD_PRIMER
    after_barcode: str = REV_PRIMER

    @classmethod
    def from_json(cls, path: Path) -> Spec:
        data = json.loads(Path(path).read_text())
        return cls(**data)


def _circular_find(haystack: str, needle: str) -> int:
    """Index of ``needle`` in a circular sequence, or -1.

    A plasmid has no canonical start, so a map saved from a rotated view holds the same
    molecule with every linear offset changed. Searching the doubled sequence makes the
    checks rotation-invariant instead of failing on a cosmetic difference.
    """
    if not needle:
        return -1
    doubled = haystack + haystack[: len(needle)]
    return doubled.find(needle)


def _common_prefix(a: str, b: str) -> int:
    """Length of the common prefix of two strings (binary search on C-level slice compares)."""
    lo, hi = 0, min(len(a), len(b))
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if a[:mid] == b[:mid]:
            lo = mid
        else:
            hi = mid - 1
    return lo


def _is_rotation(a: str, b: str) -> bool:
    """True when two circular sequences are the same molecule at a different start."""
    return len(a) == len(b) and b in (a + a)


def _circular_count(haystack: str, needle: str) -> int:
    """Occurrences of ``needle`` in a circular sequence (each start position counted once)."""
    if not needle or len(needle) > len(haystack):
        return 0
    doubled = haystack + haystack[: len(needle) - 1]
    n, at = 0, doubled.find(needle)
    while 0 <= at < len(haystack):
        n += 1
        at = doubled.find(needle, at + 1)
    return n


def read_orf(seq: str) -> tuple[int, str] | None:
    """``(start, coding)`` of the ORF from the Kozak ATG to its first in-frame stop.

    ``coding`` includes the stop codon. None when there is no Kozak, no ATG after it, or no
    in-frame stop within one turn of the (circular) sequence.
    """
    k = _circular_find(seq, KOZAK)
    if k < 0:
        return None
    start = (k + len(KOZAK)) % len(seq)
    doubled = seq + seq
    if doubled[start : start + 3] != "ATG":
        return None
    for i in range(start, start + len(seq) - 2, 3):
        if seqtools.translate(doubled[i : i + 3]) == "*":
            return start, doubled[start : i + 3]
    return None


def _tandem_in_orf(seq: str) -> tuple[str, str, int] | None:
    """``(coding, protein, cassette_aa_index)`` when the ORF carries the 51-aa tandem once."""
    orf = read_orf(seq)
    if orf is None:
        return None
    coding = orf[1]
    protein = seqtools.translate(coding[:-3])
    if protein.count(P003_CASSETTE_PEPTIDE) != 1:
        return None
    return coding, protein, protein.find(P003_CASSETTE_PEPTIDE)


def _sites_circular(seq: str, enzymes: list[str]) -> list[tuple[str, str, int]]:
    """Type IIS sites on a circular sequence, each once, positions in ``seq``'s numbering."""
    if not enzymes or len(seq) < min(len(seqtools.ENZYME_SITES[e]) for e in enzymes):
        return []
    pad = max(len(seqtools.ENZYME_SITES[e]) for e in enzymes) - 1
    return [h for h in seqtools.find_sites(seq + seq[:pad], enzymes) if h[2] < len(seq)]
