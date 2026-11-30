"""Motif definitions, sequence scanning, clustering, and tiling detection."""

from __future__ import annotations

import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import asdict, dataclass
from typing import Any

# -- who chose what ----------------------------------------------------------------------
#
# Becca, 2026-11-10: "for any manual fixes please note the agent who made the fix /
# adjustment and reasoning". The motif panel was Becca's request; every cutoff and rule below
# that she did not specify was chosen by the agent that implemented the screen. ``DECISIONS``
# carries that record so outputs can quote it (``l1_rbp_motif_summary.json`` does).

IMPLEMENTED_BY = "Claude Code session rbp-motif-screen (worktree blissful-hugle-cab8fa), PR #277"
_BECCA = "Becca, 2026-11-08 (request relayed to the rbp-motif-screen session on 2026-11-10)"
_AGENT = "Claude Code session rbp-motif-screen, 2026-11-10; no separate sign-off, shipped in PR #277 (merged by Becca 2026-11-10)"

#: name -> (decided_by, implemented_by, reason)
DECISIONS: dict[str, tuple[str, str, str]] = {
    "motif_panel": (
        _BECCA,
        IMPLEMENTED_BY,
        "PRE TGTA[ACT]ATA, CFIm25 TGTA clusters, ARE ATTTA and TTATTTA[AT][AT], CPE TTTTAT/"
        "TTTTAAT, PAS AATAAA/ATTAAA, splice donor GT[AG]AG and a simple acceptor screen, as "
        "requested; motivated by the four tiled PREs in the miR-L no-target arms",
    ),
    "cluster_window_50nt": (
        _BECCA,
        IMPLEMENTED_BY,
        "Becca asked to flag >=2 TGTA within ~50 nt; the agent applied the same window to ATTTA",
    ),
    "min_shared_20nt": (
        _AGENT,
        IMPLEMENTED_BY,
        "20 nt of identical context (motif plus flanks) separates tiled copies from chance "
        "repeats: the miR-L scramble unit is 21 nt, and two random 20-mers match at ~1e-12",
    ),
    "acceptor_12_of_15_pyrimidines": (
        _AGENT,
        IMPLEMENTED_BY,
        "Becca asked for 'a simple acceptor screen'; a YAG after >=12 pyrimidines in 15 nt is a "
        "polypyrimidine-tract heuristic with no branch point, chosen to be simple and to over-call",
    ),
    "strong_donor_MAG_GTRAGT": (
        _AGENT,
        IMPLEMENTED_BY,
        "a bare GT[AG]AG occurs about every 500 nt, so only near-consensus donors are flagged",
    ),
    "ltr_pas_to_cleavage_25nt": (
        _AGENT,
        IMPLEMENTED_BY,
        "the transcript ends at the HIV-1 R/U5 boundary, AATAAA + GCTTGCCTTGAGTGCTTCA, read off "
        "the p0039 3' LTR sequence",
    ),
    "block_only_designed_sequence": (
        _AGENT,
        IMPLEMENTED_BY,
        "natural CDSs and backbone elements (IRES2, WPRE, LTR) carry motifs that a gate cannot "
        "act on; Becca's request already separated ORF-intrinsic from shared-element hits",
    ),
    "dropout_never_blocks": (
        _AGENT,
        IMPLEMENTED_BY,
        "the p0039 stuffer is cut out during cloning and never reaches a finished construct",
    ),
}


# -- motifs ------------------------------------------------------------------------------

#: Nucleotides upstream of a ``YAG`` examined for the acceptor's pyrimidine tract, and how
#: many of them must be C/T.
ACCEPTOR_TRACT = 15
ACCEPTOR_MIN_PYRIMIDINES = 12
#: Window for TGTA / ATTTA clusters (start-to-start distance, nt).
CLUSTER_WINDOW = 50
#: Identical sequence two hits must share to count as copies of one unit.
MIN_SHARED = 20
#: Nucleotides from a terminal AATAAA to the cleavage site at the HIV-1 R/U5 boundary
#: (AATAAA + GCTTGCCTTGAGTGCTTCA).
LTR_PAS_TO_CLEAVAGE = 25


@dataclass(frozen=True)
class Motif:
    """One motif. ``pattern`` is a regex on the sense strand; ``finder`` overrides it."""

    name: str
    family: str
    pattern: str
    note: str
    #: Flag every hit (True) or only hits that cluster or tile (False).
    always_flag: bool
    #: Flag when at least two hits start within ``CLUSTER_WINDOW`` nt of each other.
    cluster: bool = False
    finder: Callable[[str], list[tuple[int, int]]] | None = None

    def find(self, seq: str) -> list[tuple[int, int]]:
        if self.finder is not None:
            return self.finder(seq)
        rx = re.compile(f"(?=({self.pattern}))")  # lookahead: overlapping hits
        return [(m.start(), m.start() + len(m.group(1))) for m in rx.finditer(seq)]


def _find_acceptors(seq: str) -> list[tuple[int, int]]:
    out = []
    for m in re.finditer(r"(?=[CT]AG)", seq):
        p = m.start()
        if p < ACCEPTOR_TRACT:
            continue
        tract = seq[p - ACCEPTOR_TRACT : p]
        if sum(c in "CT" for c in tract) >= ACCEPTOR_MIN_PYRIMIDINES:
            out.append((p - ACCEPTOR_TRACT, p + 3))
    return out


#: A donor whose exon side is ``[AC]AG`` and intron side ``GT[AG]AGT`` is close to the
#: consensus; a bare ``GT[AG]AG`` turns up about every 500 nt and is reported unflagged.
STRONG_DONOR = re.compile(r"[AC]AGGT[AG]AGT")

MOTIFS: tuple[Motif, ...] = (
    Motif("PRE", "Pumilio", "TGTA[ACT]ATA", "Pumilio response element UGUAHAUA", True),
    Motif(
        "CFIm_TGTA",
        "CFIm25",
        "TGTA",
        "CFIm25/NUDT21 UGUA; flagged when >=2 lie within 50 nt",
        False,
        cluster=True,
    ),
    Motif(
        "ARE_pentamer",
        "ARE",
        "ATTTA",
        "AU-rich element core AUUUA; flagged when >=2 lie within 50 nt",
        False,
        cluster=True,
    ),
    Motif("ARE_nonamer", "ARE", "TTATTTA[AT][AT]", "class II ARE nonamer UUAUUUAWW", True),
    Motif("CPE_TTTTAT", "CPEB", "TTTTAT", "cytoplasmic polyadenylation element UUUUAU", True),
    Motif("CPE_TTTTAAT", "CPEB", "TTTTAAT", "cytoplasmic polyadenylation element UUUUAAU", True),
    Motif("PAS_AATAAA", "PAS", "AATAAA", "canonical poly(A) signal", True),
    Motif("PAS_ATTAAA", "PAS", "ATTAAA", "second-commonest poly(A) signal", True),
    Motif(
        "splice_donor",
        "splice",
        "GT[AG]AG",
        "5' splice-site core GURAG; flagged when it matches MAG|GURAGU",
        False,
    ),
    Motif(
        "splice_acceptor",
        "splice",
        "",
        f"YAG after >={ACCEPTOR_MIN_PYRIMIDINES}/{ACCEPTOR_TRACT} pyrimidines (heuristic)",
        True,
        finder=_find_acceptors,
    ),
)
MOTIF_NAMES = tuple(m.name for m in MOTIFS)

# -- regions -----------------------------------------------------------------------------

#: Region kinds that are designed sequence. A flagged hit in one of these can be designed
#: away, so it blocks an order unless accepted with a reason.
DESIGNED_KINDS = frozenset(
    {"5'UTR", "3'UTR", "intergenic", "barcode", "handle", "spacer", "tiled", "scar", "kozak"}
)
#: Natural elements: reported, never blocking (a CDS, the IRES, the WPRE carry what they carry).
#: A ``dropout`` stuffer is cut out during cloning and never reaches a finished construct, so
#: it is reported and never blocks either.
NATURAL_KINDS = frozenset(
    {"cds", "ires", "wpre", "ltr", "intron", "exon", "promoter", "polyA", "miRNA", "element"}
)


@dataclass(frozen=True)
class Region:
    """A labelled span of the transcript, 0-based half-open."""

    start: int
    end: int
    label: str
    kind: str


@dataclass
class Hit:
    motif: str
    family: str
    start: int  # 0-based, transcript coordinates
    end: int
    match: str
    region: str = ""
    region_kind: str = ""
    copy_group: int = 0  # 0 = a single copy
    copy_number: int = 1
    cluster_size: int = 1  # same-motif hits within CLUSTER_WINDOW, this one included
    nearest_same_nt: int | None = None  # start-to-start distance to the nearest same motif
    expected: bool = False  # the transcript's own terminal poly(A) signal
    flagged: bool = False
    reason: str = ""

    @property
    def designed(self) -> bool:
        return self.region_kind in DESIGNED_KINDS

    @property
    def blocking(self) -> bool:
        return self.flagged and self.designed

    def as_row(self) -> dict[str, Any]:
        row = asdict(self)
        row["blocking"] = self.blocking
        return row


def _region_for(start: int, end: int, regions: Sequence[Region]) -> Region | None:
    """The most specific (shortest) region overlapping [start, end); None if none does."""
    best = None
    for r in regions:
        if r.start < end and start < r.end:
            if best is None or (r.end - r.start) < (best.end - best.start):
                best = r
    return best


def _shared_context(seq: str, a: int, b: int, length: int) -> int:
    """Length of identical sequence around two hits of the same ``length`` at a < b."""
    left = 0
    while a - left - 1 >= 0 and seq[a - left - 1] == seq[b - left - 1]:
        left += 1
    right = 0
    n = len(seq)
    while b + length + right < n and seq[a + length + right] == seq[b + length + right]:
        right += 1
    return left + length + right


def _copy_groups(seq: str, hits: list[Hit], min_shared: int) -> dict[int, list[int]]:
    """Union hits of one motif that share >= ``min_shared`` nt of identical context."""
    parent = list(range(len(hits)))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(len(hits)):
        for j in range(i + 1, len(hits)):
            a, b = hits[i], hits[j]
            if a.match != b.match or a.start == b.start:
                continue
            if _shared_context(seq, a.start, b.start, a.end - a.start) >= min_shared:
                parent[root(j)] = root(i)
    groups: dict[int, list[int]] = {}
    for i in range(len(hits)):
        groups.setdefault(root(i), []).append(i)
    return groups


def scan(
    seq: str,
    regions: Iterable[Region] = (),
    *,
    motifs: Sequence[Motif] = MOTIFS,
    expected_pas: Iterable[int] = (),
    min_shared: int = MIN_SHARED,
    cluster_window: int = CLUSTER_WINDOW,
) -> list[Hit]:
    """Every motif hit in ``seq`` (the transcript, sense strand), sorted by position.

    ``expected_pas`` are start positions of the transcript's intended poly(A) signal(s);
    those hits are reported with ``expected=True`` and never flagged.
    """
    seq = seq.upper().replace("U", "T")
    regions = list(regions)
    expected = set(expected_pas)
    out: list[Hit] = []
    next_group = 1
    for motif in motifs:
        hits = []
        for s, e in motif.find(seq):
            # An acceptor is placed by its YAG (the 3' splice site), not by its tract.
            r = _region_for(e - 3 if motif.finder is _find_acceptors else s, e, regions)
            hits.append(
                Hit(
                    motif.name,
                    motif.family,
                    s,
                    e,
                    seq[s:e],
                    region=r.label if r else "",
                    region_kind=r.kind if r else "",
                )
            )
        if not hits:
            continue
        starts = [h.start for h in hits]
        for h in hits:
            others = [abs(x - h.start) for x in starts if x != h.start]
            h.nearest_same_nt = min(others) if others else None
            h.cluster_size = sum(abs(x - h.start) <= cluster_window for x in starts)
        groups = _copy_groups(seq, hits, min_shared)
        for members in sorted(groups.values()):
            if len(members) < 2:
                continue
            for i in members:
                hits[i].copy_group = next_group
                hits[i].copy_number = len(members)
            next_group += 1
        for h in hits:
            reasons = []
            if motif.family == "PAS" and h.start in expected:
                h.expected = True
            elif motif.always_flag:
                reasons.append(motif.name)
            if motif.cluster and h.cluster_size >= 2:
                reasons.append(f"cluster of {h.cluster_size} within {cluster_window} nt")
            if motif.name == "splice_donor" and STRONG_DONOR.match(seq, max(h.start - 3, 0)):
                if h.start >= 3:
                    reasons.append("near-consensus donor MAG|GTRAGT")
            if h.copy_number >= 2 and not h.expected:
                reasons.append(f"tiled x{h.copy_number}")
            h.flagged = bool(reasons)
            h.reason = "; ".join(reasons)
        out.extend(hits)
    out.sort(key=lambda h: (h.start, h.motif))
    return out


def summarize(hits: Iterable[Hit]) -> dict[str, int]:
    """Hit count per motif (every motif present, zero when absent)."""
    counts = dict.fromkeys(MOTIF_NAMES, 0)
    for h in hits:
        counts[h.motif] += 1
    return counts
