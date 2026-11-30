"""Sequence-design helpers for Type IIS / Golden Gate construct assembly.

Gene symbol -> Ensembl stable ID -> codon-optimized or minimally-domesticated
CDS, plus a constraint-based DNA barcode generator.

A shared team utility with three independent features:

**1. Codon recoding** (:func:`recode_gene`, CLI ``recode``). Given a human
gene symbol it:

1. Resolves the symbol to an Ensembl **gene stable ID** (ENSG) on the latest
   GRCh38 assembly via the Ensembl REST API, and picks the **canonical**
   transcript (which matches MANE Select for the large majority of genes).
2. Downloads that transcript's coding sequence (CDS).
3. Runs a single `DNA Chisel <https://github.com/Edinburgh-Genome-Foundry/DnaChisel>`_
   optimization that jointly (a) codon-optimizes to a *Homo sapiens* usage
   profile, (b) removes every chosen restriction-enzyme recognition site
   (both strands), (c) keeps %GC within a windowed target, and (d) avoids
   homopolymer runs and repeated k-mers — all while an ``EnforceTranslation``
   constraint keeps the protein byte-for-byte identical.

**2. Minimal-edit domestication** (:func:`domesticate_gene` / :func:`domesticate`,
CLI ``domesticate``). For when you want the *native* codon usage left alone —
this only removes restriction sites, changing as few nucleotides as possible
(via DNA Chisel's ``AvoidChanges`` objective), with no codon optimization, no
GC windowing, and no repeat handling. ``domesticate()`` also works on
non-coding sequences (an IRES, a UTR) via ``preserve_translation=False``,
since there's no protein to keep constant there at all.

**3. Barcode generation** (:func:`generate_barcode`, CLI ``barcode``). Draws a
random DNA barcode of a chosen length that satisfies a %GC window, a
homopolymer-run limit, and freedom from chosen restriction-enzyme sites (plus
any other motif you want to avoid, e.g. the polyA signal ``AATAAA``) — for
tagging individual constructs (e.g. one barcode per receptor/ORF in a pooled
surface-protein screen) so each can be identified later by gDNA/amplicon
sequencing.

Design notes
------------
* Stable IDs, not symbols, are the durable identifier for recoding. The
  result records the ENSG (versioned + unversioned), the canonical ENST, and
  the ENSP so the provenance survives a symbol rename.
* Recoding and domestication both depend on ``dnachisel`` (+ its
  ``numpy``/``biopython`` transitive deps, already used elsewhere in this
  repo). An earlier version of this module did its own "most-frequent-codon +
  iterative site-scrub" pass for recoding; that greedy approach reliably
  clears sites but, for repeat-heavy stretches (e.g. Gly/Ser linkers), tends
  to pick the *same* synonymous codon for every occurrence of a residue — a
  monotonous, repeat-prone sequence that's a real synthesis/recombination
  liability. DNA Chisel solves codon usage, site avoidance, GC windowing, and
  repeat avoidance **jointly** instead of sequentially, which avoids that
  failure mode.
* ``domesticate()`` is the same joint-solving idea applied to a different
  goal: instead of optimizing codon usage, its only objective is minimizing
  total edits from the input. Useful whenever "codon-optimize this" isn't
  what you want — a native sequence you want to keep recognizable, or a
  structural RNA element (IRES, UTR) where codon optimization doesn't apply
  at all and blind editing risks disrupting secondary structure. It still
  cannot verify that RNA secondary structure survives an edit — only that
  translation is unchanged when ``preserve_translation=True``.
* Barcode generation is rejection sampling: draw a random sequence, check
  every constraint, retry on failure. All constraints here are independently
  satisfiable, so this converges in a handful of draws for typical
  parameters (e.g. a 20-nt barcode at 40-60% GC). This part remains
  stdlib-only (``random``) — no DNA Chisel dependency.

CLI
---
    uv run python -m deliverome_analysis.seqtools recode TF
    uv run python -m deliverome_analysis.seqtools recode TF --output tf.fasta --json tf.json
    uv run python -m deliverome_analysis.seqtools domesticate TF --enzymes BbsI,Esp3I,BsaI
    uv run python -m deliverome_analysis.seqtools barcode --length 20 --label TFRC
"""

from __future__ import annotations

from ._constants import (
    _COMPLEMENT,
    CODON_TABLE_SPECIES,
    DEFAULT_BARCODE_AVOID_MOTIFS,
    DEFAULT_GC_MAX,
    DEFAULT_GC_MIN,
    DEFAULT_GC_WINDOW,
    DEFAULT_JUNCTION_SEED,
    DEFAULT_KMER_UNIQUENESS_K,
    DEFAULT_LINKER_GC_MAX,
    DEFAULT_LINKER_GC_MIN,
    DEFAULT_LINKER_MAX_HOMOPOLYMER,
    DEFAULT_MAX_HOMOPOLYMER,
    DEFAULT_MAX_INTERNAL_REPEAT,
    DEFAULT_MAX_JUNCTION_IDENTITY,
    DEFAULT_MIN_CODON_USAGE,
    DEFAULT_RECOMBINOGENIC_K,
    ENZYME_SITES,
    GENBANK_ANNOTATION_WIDTH,
    GENETIC_CODE,
    codon_usage,
    common_suffix,
    fasta_by_id,
    fasta_id,
    find_sites,
    forbidden_patterns,
    gc_content,
    overlong_genbank_words,
    read_fasta,
    reverse_complement,
    split_codons,
    synonymous_codons,
    translate,
)
from ._domesticate import (
    _DOMESTICATION_DONOR6,
    _DOMESTICATION_POLYA,
    BarcodeResult,
    _clean_domestication_motifs,
    dnachisel_optimize,
    domesticate,
    generate_barcode,
    has_homopolymer_run,
)
from ._ensembl import (
    ENSEMBL_REST,
    USER_AGENT,
    GeneRecord,
    RecodeResult,
    _build_parser,
    _ensembl_request,
    _run_barcode,
    _run_domesticate,
    _run_recode,
    domesticate_gene,
    fetch_cds,
    main,
    recode_gene,
    resolve_gene,
)
from ._homology import (
    _TRACT_BASE,
    _TRACT_CODE,
    _TRACT_LADDER_STEP,
    WALTON_SWAP_K,
    SwapRisk,
    TractIndex,
    barcode_swap_rate,
    barcode_swap_risk,
    longest_shared_across_pool,
    longest_shared_tract,
)
from ._library_linkers import (
    JunctionHomology,
    LibraryLinkerPlan,
    _common_prefix,
    _common_suffix,
    _junction_pairs,
    diversify_library_linkers,
    junction_homology,
)
from ._linkers import (
    LinkerVariant,
    _check_fixed,
    _end_codon_map,
    _free_end_samplers,
    _gc_tilted_weights,
    _linker_failure_message,
    _prepare_linker_codons,
    achievable_gc,
    core_kmers,
    diversify_linker,
    end_capacity,
    max_internal_repeat,
    pin_codons,
    variable_kmers,
)

__all__ = [
    "CODON_TABLE_SPECIES",
    "DEFAULT_BARCODE_AVOID_MOTIFS",
    "DEFAULT_GC_MAX",
    "DEFAULT_GC_MIN",
    "DEFAULT_GC_WINDOW",
    "DEFAULT_JUNCTION_SEED",
    "DEFAULT_KMER_UNIQUENESS_K",
    "DEFAULT_LINKER_GC_MAX",
    "DEFAULT_LINKER_GC_MIN",
    "DEFAULT_LINKER_MAX_HOMOPOLYMER",
    "DEFAULT_MAX_HOMOPOLYMER",
    "DEFAULT_MAX_INTERNAL_REPEAT",
    "DEFAULT_MAX_JUNCTION_IDENTITY",
    "DEFAULT_MIN_CODON_USAGE",
    "DEFAULT_RECOMBINOGENIC_K",
    "ENSEMBL_REST",
    "ENZYME_SITES",
    "GENBANK_ANNOTATION_WIDTH",
    "GENETIC_CODE",
    "USER_AGENT",
    "WALTON_SWAP_K",
    "_COMPLEMENT",
    "_DOMESTICATION_DONOR6",
    "_DOMESTICATION_POLYA",
    "_TRACT_BASE",
    "_TRACT_CODE",
    "_TRACT_LADDER_STEP",
    "BarcodeResult",
    "GeneRecord",
    "JunctionHomology",
    "LibraryLinkerPlan",
    "LinkerVariant",
    "RecodeResult",
    "SwapRisk",
    "TractIndex",
    "_build_parser",
    "_check_fixed",
    "_clean_domestication_motifs",
    "_common_prefix",
    "_common_suffix",
    "_end_codon_map",
    "_ensembl_request",
    "_free_end_samplers",
    "_gc_tilted_weights",
    "_junction_pairs",
    "_linker_failure_message",
    "_prepare_linker_codons",
    "_run_barcode",
    "_run_domesticate",
    "_run_recode",
    "achievable_gc",
    "barcode_swap_rate",
    "barcode_swap_risk",
    "codon_usage",
    "common_suffix",
    "core_kmers",
    "diversify_library_linkers",
    "diversify_linker",
    "dnachisel_optimize",
    "domesticate",
    "domesticate_gene",
    "end_capacity",
    "fasta_by_id",
    "fasta_id",
    "fetch_cds",
    "find_sites",
    "forbidden_patterns",
    "gc_content",
    "generate_barcode",
    "has_homopolymer_run",
    "junction_homology",
    "longest_shared_across_pool",
    "longest_shared_tract",
    "main",
    "max_internal_repeat",
    "overlong_genbank_words",
    "pin_codons",
    "read_fasta",
    "recode_gene",
    "resolve_gene",
    "reverse_complement",
    "split_codons",
    "synonymous_codons",
    "translate",
    "variable_kmers",
]
