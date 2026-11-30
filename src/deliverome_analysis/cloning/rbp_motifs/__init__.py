"""RNA-binding-protein and RNA-processing motifs on the transcribed strand of a construct.

Construct checks already screen restriction sites, poly(A) signals inside barcodes, splice
sites inside the barcode pool and human miRNA seeds. None of them looks for motifs that a
cellular RNA-binding protein reads to lower expression. The miR-L no-target arms
(P-0017/P-0019/P-0021) show why that matters: their scramble block tiles
``TACTTGTAAATACTATTCTAT`` four times, every copy carries a perfect Pumilio response
element, and so the 3'UTR between barcode and WPRE has four PREs. Those arms express
~2-3x lower than their target-site partners in S6E5. The PREs are a likely cause, not a
proven one. The general lesson is that tiling multiplies a single chance hit, so this
module reports copy number as well as presence.

Motifs (DNA alphabet, sense strand of the transcript):

======================  ==========================  =========================================
name                    pattern                     read by / effect
======================  ==========================  =========================================
``PRE``                 ``TGTA[ACT]ATA``            Pumilio 1/2 (UGUAHAUA); decay, repression
``CFIm_TGTA``           ``TGTA``                    CFIm25/NUDT21; clusters (>=2 within 50 nt)
                                                    recruit alternative 3'-end processing
``ARE_pentamer``        ``ATTTA``                   AU-rich element core; flagged in clusters
``ARE_nonamer``         ``TTATTTA[AT][AT]``         class II ARE (TTP, HuR); decay
``CPE``                 ``TTTTA(A)T``               CPEB; poly(A) length control near a PAS
``PAS``                 ``AATAAA`` / ``ATTAAA``     cryptic cleavage/polyadenylation
``splice_donor``        ``GT[AG]AG``                5' splice site core
``splice_acceptor``     pyrimidine tract + ``YAG``  3' splice site (heuristic, see below)
======================  ==========================  =========================================

The acceptor screen is a heuristic: a ``[CT]AG`` whose 15 preceding nucleotides hold at
least 12 pyrimidines. It ignores the branch point, so it over-calls; treat its hits as
places to look.

:func:`scan` takes a sequence (already oriented as the transcript) plus annotated
:class:`Region` spans and returns every :class:`Hit` with its position, the region it falls
in, and its copy number. Two hits of the same motif are *copies* when they sit in at least
``min_shared`` nt of identical sequence (motif plus flanks), which is what tandem tiling
produces and what independent chance hits almost never do.

:func:`transcription_units` finds the Pol II transcripts in a GenBank plasmid map (internal
promoter to the 3' LTR R end, or to the same-strand poly(A) signal) and
:func:`screen_record` runs :func:`scan` over each, labelling hits with the map's own
features. Whether a flagged hit should block an order is decided by region kind: hits in
designed sequence (UTRs, barcodes, handles, spacers, tiled elements, cloning scars) block,
hits inside natural elements (CDS, IRES, WPRE, LTR, introns) are reported only.
"""

from __future__ import annotations

from ._genbank import (
    _ELEMENT_PRIMER as _ELEMENT_PRIMER,
)
from ._genbank import (
    _SCAR as _SCAR,
)
from ._genbank import (
    NON_EXPRESSION_PROMOTERS,
    TranscriptionUnit,
    UnitHits,
    classify,
    screen_genbank,
    screen_record,
    transcription_units,
)
from ._genbank import (
    _is_expression_promoter as _is_expression_promoter,
)
from ._genbank import (
    _label as _label,
)
from ._genbank import (
    _unit as _unit,
)
from ._motifs import (
    _AGENT as _AGENT,
)
from ._motifs import (
    _BECCA as _BECCA,
)
from ._motifs import (
    ACCEPTOR_MIN_PYRIMIDINES,
    ACCEPTOR_TRACT,
    CLUSTER_WINDOW,
    DECISIONS,
    DESIGNED_KINDS,
    IMPLEMENTED_BY,
    LTR_PAS_TO_CLEAVAGE,
    MIN_SHARED,
    MOTIF_NAMES,
    MOTIFS,
    NATURAL_KINDS,
    STRONG_DONOR,
    Hit,
    Motif,
    Region,
    scan,
    summarize,
)
from ._motifs import (
    _copy_groups as _copy_groups,
)
from ._motifs import (
    _find_acceptors as _find_acceptors,
)
from ._motifs import (
    _region_for as _region_for,
)
from ._motifs import (
    _shared_context as _shared_context,
)

__all__ = [
    "ACCEPTOR_MIN_PYRIMIDINES",
    "ACCEPTOR_TRACT",
    "CLUSTER_WINDOW",
    "DECISIONS",
    "DESIGNED_KINDS",
    "IMPLEMENTED_BY",
    "LTR_PAS_TO_CLEAVAGE",
    "MIN_SHARED",
    "MOTIFS",
    "MOTIF_NAMES",
    "NATURAL_KINDS",
    "NON_EXPRESSION_PROMOTERS",
    "STRONG_DONOR",
    "Hit",
    "Motif",
    "Region",
    "TranscriptionUnit",
    "UnitHits",
    "classify",
    "scan",
    "screen_genbank",
    "screen_record",
    "summarize",
    "transcription_units",
]
