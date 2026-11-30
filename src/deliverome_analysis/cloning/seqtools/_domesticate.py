"""Sequence domestication (dnachisel) and barcode generation."""

from __future__ import annotations

import random
import re
from dataclasses import asdict, dataclass
from typing import Any

import dnachisel as dc
import numpy as np

from ._constants import (
    CODON_TABLE_SPECIES,
    DEFAULT_BARCODE_AVOID_MOTIFS,
    DEFAULT_GC_MAX,
    DEFAULT_GC_MIN,
    DEFAULT_GC_WINDOW,
    DEFAULT_KMER_UNIQUENESS_K,
    DEFAULT_MAX_HOMOPOLYMER,
    ENZYME_SITES,
    GENETIC_CODE,
    find_sites,
    forbidden_patterns,
    gc_content,
    split_codons,
    synonymous_codons,
)


def dnachisel_optimize(
    cds: str,
    enzymes: list[str],
    gc_min: float = DEFAULT_GC_MIN,
    gc_max: float = DEFAULT_GC_MAX,
    gc_window: int = DEFAULT_GC_WINDOW,
    max_homopolymer: int = DEFAULT_MAX_HOMOPOLYMER,
    kmer_uniqueness_k: int = DEFAULT_KMER_UNIQUENESS_K,
    seed: int | None = None,
) -> tuple[str, list[str]]:
    """Codon-optimize + domesticate a CDS in one DNA Chisel solve.

    Unlike a sequential "optimize, then scrub sites" pass, this jointly
    satisfies codon usage, restriction-site avoidance, a windowed %GC target,
    and homopolymer avoidance, with k-mer uniqueness as a secondary objective
    (soft — see below). ``EnforceTranslation`` guarantees the protein is
    unchanged; the caller should still re-verify this (see ``recode_gene``),
    treating it as a correctness gate rather than trusting DNA Chisel alone.

    ``kmer_uniqueness_k`` is deliberately an *objective*, not a hard
    constraint: a hard uniqueness requirement is unsatisfiable for genuinely
    repetitive protein regions (e.g. a run of several Glycines has only 4
    synonymous codons to draw from), which would raise DNA Chisel's
    ``NoSolutionError`` for entirely legitimate sequences. As an objective it
    still meaningfully reduces repeats without ever blocking a solve.

    Returns the optimized CDS and a list of human-readable warnings (empty on
    full success; a failed hard constraint is reported here rather than
    raised, mirroring the shape callers expect from a domestication pass).
    """
    if seed is not None:
        np.random.seed(seed)

    unknown = set(enzymes) - set(ENZYME_SITES)
    if unknown:
        raise ValueError(f"Unknown enzyme(s): {sorted(unknown)}. Known: {sorted(ENZYME_SITES)}")

    homopolymer_run = max_homopolymer + 1  # AvoidPattern forbids this exact run length
    constraints = [
        dc.EnforceTranslation(),
        dc.EnforceGCContent(mini=gc_min, maxi=gc_max, window=gc_window),
        *(dc.AvoidPattern(dc.EnzymeSitePattern(name)) for name in enzymes),
        *(dc.AvoidPattern(dc.HomopolymerPattern(base, homopolymer_run)) for base in "ATGC"),
    ]
    objectives = [
        dc.CodonOptimize(species=CODON_TABLE_SPECIES, method="match_codon_usage"),
        dc.UniquifyAllKmers(k=kmer_uniqueness_k, boost=1.0),
    ]

    problem = dc.DnaOptimizationProblem(
        sequence=cds, constraints=constraints, objectives=objectives, logger=None
    )
    warnings: list[str] = []
    try:
        problem.resolve_constraints()
    except dc.NoSolutionError as err:
        warnings.append(f"DNA Chisel could not satisfy all constraints: {err}")

    try:
        problem.optimize()
    except dc.NoSolutionError as err:
        # Objective optimization can occasionally re-violate a constraint
        # that resolve_constraints() had already satisfied (e.g. a local
        # exhaustive search for CodonOptimize nudging a windowed %GC target
        # out of bounds). Re-resolve before giving up, since the sequence at
        # this point is otherwise almost fully optimized.
        warnings.append(f"DNA Chisel optimization step hit a conflict: {err}")
        try:
            problem.resolve_constraints()
        except dc.NoSolutionError as err2:
            warnings.append(f"DNA Chisel could not re-resolve after optimization: {err2}")

    return problem.sequence, warnings


_DOMESTICATION_POLYA = ("AATAAA", "ATTAAA")
_DOMESTICATION_DONOR6 = re.compile(r"GT[AG]AGT")


def _clean_domestication_motifs(original: str, domesticated: str, enzymes: list[str]) -> str:
    """Replace any domestication edit that introduced a poly(A) signal or 6-mer splice donor.

    Inspects only codons changed relative to ``original``; if the edit increased the count of
    ``AATAAA``, ``ATTAAA``, or ``GT[AG]AGT`` in the local window, substitutes the highest-usage
    synonymous human codon that keeps ``enzymes`` clear without creating any of those motifs.
    """
    if len(original) != len(domesticated) or len(domesticated) % 3 != 0:
        return domesticated
    syn = synonymous_codons(min_usage=0.10)
    codons = split_codons(domesticated)
    orig_codons = split_codons(original)
    for ci, (old_c, new_c) in enumerate(zip(orig_codons, codons, strict=True)):
        if old_c == new_c:
            continue
        pos = 3 * ci
        cur_seq = "".join(codons)
        w_orig = original[max(0, pos - 6) : pos + 9]
        w_new = cur_seq[max(0, pos - 6) : pos + 9]
        bad_polya = sum(w_new.count(p) for p in _DOMESTICATION_POLYA) > sum(
            w_orig.count(p) for p in _DOMESTICATION_POLYA
        )
        bad_donor = len(_DOMESTICATION_DONOR6.findall(w_new)) > len(
            _DOMESTICATION_DONOR6.findall(w_orig)
        )
        if not (bad_polya or bad_donor):
            continue
        aa = GENETIC_CODE.get(old_c, "")
        if not aa or aa == "*":
            continue
        best: tuple[float, str] | None = None
        for cand_c, freq in syn.get(aa, []):
            if cand_c == new_c:
                continue
            codons[ci] = cand_c
            cand_seq = "".join(codons)
            w_c = cand_seq[max(0, pos - 6) : pos + 9]
            if find_sites(w_c, enzymes):
                continue
            if sum(w_c.count(p) for p in _DOMESTICATION_POLYA) > sum(
                w_orig.count(p) for p in _DOMESTICATION_POLYA
            ):
                continue
            if len(_DOMESTICATION_DONOR6.findall(w_c)) > len(_DOMESTICATION_DONOR6.findall(w_orig)):
                continue
            if best is None or freq > best[0]:
                best = (freq, cand_c)
        codons[ci] = best[1] if best is not None else new_c
    return "".join(codons)


def domesticate(
    sequence: str,
    enzymes: list[str],
    preserve_translation: bool = True,
    seed: int | None = None,
    avoid_harmful_motifs: bool = True,
) -> tuple[str, list[str]]:
    """Remove restriction sites with the fewest possible nucleotide changes.

    Unlike :func:`dnachisel_optimize`, this does **not** codon-optimize —
    there is no ``CodonOptimize`` objective, no GC-content window, and no
    homopolymer/repeat handling. It only does two things: (1) forbid the
    given enzymes' recognition sites (both strands) as hard constraints, and
    (2) minimize the total number of nucleotide edits from the input via
    DNA Chisel's ``AvoidChanges`` objective. The result is the original
    sequence with the smallest possible set of point mutations needed to
    clear every site. When ``preserve_translation=True`` and
    ``avoid_harmful_motifs=True`` (the default), any edited codon that would
    introduce a new ``AATAAA``/``ATTAAA`` poly(A) signal or ``GT[AG]AGT``
    consensus splice donor is swapped to a clean synonymous codon whenever one
    exists.

    Use this when you want to keep a native/original sequence as close to
    unchanged as possible — e.g. domesticating a real gene's native codon
    usage, or a non-coding element (an IRES, a UTR) where there's no protein
    to preserve and codon optimization doesn't apply at all.

    ``preserve_translation=True`` (the default) adds an ``EnforceTranslation``
    constraint, so this only works on an in-frame CDS in that mode; pass
    ``False`` for non-coding sequences (the input needn't be a multiple of 3).

    Returns the domesticated sequence and a list of human-readable warnings
    (empty on full success).
    """
    if seed is not None:
        np.random.seed(seed)

    unknown = set(enzymes) - set(ENZYME_SITES)
    if unknown:
        raise ValueError(f"Unknown enzyme(s): {sorted(unknown)}. Known: {sorted(ENZYME_SITES)}")

    constraints: list[Any] = [dc.AvoidPattern(dc.EnzymeSitePattern(name)) for name in enzymes]
    if preserve_translation:
        constraints.insert(0, dc.EnforceTranslation())

    problem = dc.DnaOptimizationProblem(
        sequence=sequence,
        constraints=constraints,
        objectives=[dc.AvoidChanges()],
        logger=None,
    )
    warnings: list[str] = []
    try:
        problem.resolve_constraints()
    except dc.NoSolutionError as err:
        warnings.append(f"DNA Chisel could not satisfy all constraints: {err}")

    try:
        problem.optimize()
    except dc.NoSolutionError as err:
        warnings.append(f"DNA Chisel optimization step hit a conflict: {err}")
        try:
            problem.resolve_constraints()
        except dc.NoSolutionError as err2:
            warnings.append(f"DNA Chisel could not re-resolve after optimization: {err2}")

    result = problem.sequence
    if preserve_translation and avoid_harmful_motifs:
        result = _clean_domestication_motifs(sequence.upper(), result.upper(), enzymes)
    return result, warnings


def has_homopolymer_run(seq: str, max_run: int) -> bool:
    """True if ``seq`` contains a run of the same base longer than ``max_run``.

    ``max_run=2`` (the default used by :func:`generate_barcode`) disallows any
    run of 3+ identical bases, i.e. no ``AAA``/``TTT``/``GGG``/``CCC``.

    Every run is measured, including the runs of length 1 contributed by a
    base that differs from its neighbours. ``max_run=0`` is therefore
    unsatisfiable for any non-empty sequence, which is what makes it a valid
    way to express "these constraints cannot be met".
    """
    run = 0
    previous = ""
    for base in seq:
        run = run + 1 if base == previous else 1
        if run > max_run:
            return True
        previous = base
    return False


@dataclass
class BarcodeResult:
    """A generated barcode plus the constraints it was drawn to satisfy."""

    sequence: str
    length: int
    gc_content: float
    max_homopolymer: int
    enzymes: list[str]
    avoid_motifs: list[str]
    label: str | None = None
    attempts: int = 0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def fasta(self) -> str:
        header = f">barcode|{self.label or 'unlabeled'}|{self.length}nt|GC{self.gc_content:.2f}"
        return f"{header}\n{self.sequence}\n"


def generate_barcode(
    length: int = 20,
    gc_min: float = 0.40,
    gc_max: float = 0.60,
    max_homopolymer: int = 2,
    enzymes: list[str] | None = None,
    avoid_motifs: list[str] | None = None,
    avoid_start_atg: bool = True,
    existing: set[str] | None = None,
    label: str | None = None,
    max_attempts: int = 200_000,
    rng: random.Random | None = None,
) -> BarcodeResult:
    """Draw a random DNA barcode meeting length/GC/homopolymer/site constraints.

    Rejection sampling: draw ``length`` random bases, check every constraint,
    retry on failure. Fails loudly (``RuntimeError``) rather than silently
    returning a barcode that violates a constraint.

    Parameters
    ----------
    length:
        Barcode length in nt. 20 is a reasonable default for a pooled library
        of tens of thousands of constructs — long enough to keep collisions
        negligible even with heavy per-construct barcode redundancy, short
        enough to read cleanly in one amplicon.
    gc_min, gc_max:
        Inclusive %GC window (0-1). Extreme GC content hurts synthesis and
        sequencing quality; 0.40-0.60 is a safe general-purpose window.
    max_homopolymer:
        Longest allowed run of an identical base (``2`` disallows any run of
        3+). Homopolymers hurt synthesis fidelity and can cause sequencer
        slippage/miscalls.
    enzymes:
        Names from :data:`ENZYME_SITES` whose recognition sites (both
        strands) must not appear in the barcode. Defaults to ``["BbsI",
        "Esp3I"]`` to match this module's default Golden Gate enzymes.
    avoid_motifs:
        Additional literal motifs to exclude (checked as given; pass the
        reverse complement too if you need both strands covered). Defaults
        to the canonical polyA signal ``AATAAA``.
    avoid_start_atg:
        If true (default), reject barcodes starting with ``ATG`` so a
        barcode placed just after a stop codon can't read as a spurious
        start codon.
    existing:
        A set of previously used barcodes to avoid, for building up a
        non-colliding pool one call at a time.
    label:
        Free-text label recorded on the result (e.g. a gene/construct name).
    rng:
        Inject a seeded :class:`random.Random` for deterministic/testable
        output; a fresh one is created otherwise.
    """
    enzymes = enzymes if enzymes is not None else ["BbsI", "Esp3I"]
    avoid_motifs = (
        list(avoid_motifs) if avoid_motifs is not None else list(DEFAULT_BARCODE_AVOID_MOTIFS)
    )
    existing = existing or set()
    rng = rng or random.Random()

    unknown = set(enzymes) - set(ENZYME_SITES)
    if unknown:
        raise ValueError(f"Unknown enzyme(s): {sorted(unknown)}. Known: {sorted(ENZYME_SITES)}")
    if not 0.0 <= gc_min <= gc_max <= 1.0:
        raise ValueError(f"Invalid GC window: gc_min={gc_min}, gc_max={gc_max}")

    site_patterns = forbidden_patterns(enzymes)
    motif_patterns = [m.upper() for m in avoid_motifs]
    bases = "ACGT"

    for attempt in range(1, max_attempts + 1):
        seq = "".join(rng.choice(bases) for _ in range(length))
        gc = gc_content(seq)
        if not (gc_min <= gc <= gc_max):
            continue
        if has_homopolymer_run(seq, max_homopolymer):
            continue
        if avoid_start_atg and seq.startswith("ATG"):
            continue
        if any(p in seq for p in site_patterns):
            continue
        if any(m in seq for m in motif_patterns):
            continue
        if seq in existing:
            continue
        return BarcodeResult(
            sequence=seq,
            length=length,
            gc_content=gc,
            max_homopolymer=max_homopolymer,
            enzymes=enzymes,
            avoid_motifs=avoid_motifs,
            label=label,
            attempts=attempt,
        )

    raise RuntimeError(
        f"Could not generate a {length}-nt barcode meeting constraints after "
        f"{max_attempts} attempts; relax the GC window, homopolymer limit, "
        "or motif/enzyme list."
    )
