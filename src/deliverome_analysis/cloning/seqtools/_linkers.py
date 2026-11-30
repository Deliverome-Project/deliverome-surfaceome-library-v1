"""Synonymous linker diversification with GC, homopolymer, repeat, and k-mer constraints."""

from __future__ import annotations

import itertools
import math
import random
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass
from typing import Any

from ._constants import (
    CODON_TABLE_SPECIES,
    DEFAULT_LINKER_GC_MAX,
    DEFAULT_LINKER_GC_MIN,
    DEFAULT_LINKER_MAX_HOMOPOLYMER,
    DEFAULT_MAX_INTERNAL_REPEAT,
    DEFAULT_MAX_JUNCTION_IDENTITY,
    DEFAULT_MIN_CODON_USAGE,
    DEFAULT_RECOMBINOGENIC_K,
    ENZYME_SITES,
    GENETIC_CODE,
    forbidden_patterns,
    gc_content,
    synonymous_codons,
    translate,
)
from ._domesticate import has_homopolymer_run


def max_internal_repeat(seq: str) -> int:
    """Length of the longest substring occurring more than once in ``seq``.

    Direct repeats only — these are the homologous-recombination and slippage
    substrate. Inverted repeats (hairpins) are a different problem and are not
    measured here.
    """
    n = len(seq)
    if n < 2:
        return 0

    def repeats(k: int) -> bool:
        if k <= 0:
            return True
        seen: set[str] = set()
        for i in range(n - k + 1):
            sub = seq[i : i + k]
            if sub in seen:
                return True
            seen.add(sub)
        return False

    lo, hi = 0, n - 1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if repeats(mid):
            lo = mid
        else:
            hi = mid - 1
    return lo


def core_kmers(core: str, k: int) -> set[str]:
    """Every k-mer lying wholly inside ``core``.

    Junction-spanning k-mers are deliberately excluded: they are partly fixed
    by the flanking ORF, so excluding them would make same-flank members
    unsatisfiable rather than merely constrained. Run-through across a junction
    is bounded by ``max_junction_identity`` instead.
    """
    return {core[i : i + k] for i in range(len(core) - k + 1)}


def pin_codons(reference: str, peptide: str, segments: Iterable[str]) -> dict[int, str]:
    """Codons to hold constant: every residue of each ``segments`` peptide, read off ``reference``.

    ``reference`` is an existing, validated encoding of ``peptide`` -- for the tag cassette,
    p003's -- and each segment (a tag such as SpyTag003 or ALFA) must occur exactly once in
    ``peptide``. The result is the ``fixed_codons`` argument of :func:`diversify_linker` and
    :func:`diversify_library_linkers`: those codons are copied verbatim into every
    encoding, so only the residues outside the segments are recoded.
    """
    reference = reference.upper()
    if len(reference) != 3 * len(peptide) or translate(reference) != peptide:
        raise ValueError("reference is not an encoding of peptide")
    fixed: dict[int, str] = {}
    for seg in segments:
        start = peptide.find(seg)
        if start < 0 or peptide.find(seg, start + 1) >= 0:
            raise ValueError(f"segment {seg!r} must occur exactly once in the peptide")
        for i in range(start, start + len(seg)):
            fixed[i] = reference[3 * i : 3 * i + 3]
    return fixed


def _check_fixed(peptide: str, fixed_codons: Mapping[int, str] | None) -> dict[int, str]:
    fixed = {int(i): c.upper() for i, c in (fixed_codons or {}).items()}
    for i, codon in fixed.items():
        if not 0 <= i < len(peptide):
            raise ValueError(f"fixed codon index {i} is outside the {len(peptide)}-aa peptide")
        if GENETIC_CODE.get(codon) != peptide[i]:
            raise ValueError(f"fixed codon {codon} at {i} does not encode {peptide[i]!r}")
    return fixed


def variable_kmers(dna: str, k: int, fixed_codons: Mapping[int, str] | None = None) -> set[str]:
    """:func:`core_kmers` less the windows lying wholly inside fixed codons.

    A window inside a pinned tag is identical in every encoding by design, so counting it
    would make every pair of members look equally overlapped and leave ``"minimize"``
    nothing to rank. Only the windows a codon choice can change are compared.
    """
    if not fixed_codons:
        return core_kmers(dna, k)
    pinned = bytearray(len(dna))
    for i in fixed_codons:
        pinned[3 * i : 3 * i + 3] = b"\x01\x01\x01"
    return {dna[i : i + k] for i in range(len(dna) - k + 1) if not all(pinned[i : i + k])}


def achievable_gc(
    peptide: str,
    min_usage: float = DEFAULT_MIN_CODON_USAGE,
    species: str = CODON_TABLE_SPECIES,
) -> tuple[float, float]:
    """Lowest and highest %GC any synonymous encoding of ``peptide`` can reach.

    Glycine is ``GGN``, so a Gly-rich linker cannot be brought down to a typical
    whole-CDS GC window however the codons are chosen. Call this before setting
    ``gc_min``/``gc_max`` rather than discovering it as a sampling failure.
    """
    table = synonymous_codons(min_usage=min_usage, species=species)
    lo = hi = 0
    for aa in peptide:
        counts = [c.count("G") + c.count("C") for c, _ in table[aa]]
        lo += min(counts)
        hi += max(counts)
    n = 3 * len(peptide)
    return (lo / n, hi / n) if n else (0.0, 0.0)


def _gc_tilted_weights(
    choices: list[list[str]],
    weights: list[list[float]],
    target_gc: float,
) -> list[list[float]]:
    """Reweight synonymous codons so the expected %GC lands on ``target_gc``.

    An exponential tilt ``w' = w * exp(-lam * gc)`` with one ``lam`` shared
    across every position: the minimum-relative-entropy adjustment to the usage
    distribution that meets the GC constraint in expectation, so it distorts
    codon usage as little as the target allows. Without it, rejection sampling
    on a Gly-rich peptide spends thousands of draws fighting the usage
    distribution's own GC bias (measured: ~18,000 draws and a 45% failure rate
    for 4x GGGGS at gc_max=0.65, versus ~13 draws with the tilt).
    """
    gcs = [[c.count("G") + c.count("C") for c in opts] for opts in choices]
    total = 3 * len(choices)

    def expected(lam: float) -> float:
        acc = 0.0
        for w, g in zip(weights, gcs, strict=True):
            tilted = [wi * math.exp(-lam * gi) for wi, gi in zip(w, g, strict=True)]
            z = sum(tilted)
            acc += sum(ti * gi for ti, gi in zip(tilted, g, strict=True)) / z
        return acc / total

    lo, hi = -20.0, 20.0
    if expected(hi) > target_gc or expected(lo) < target_gc:
        return weights  # target outside the reachable range; let rejection handle it
    for _ in range(60):
        mid = (lo + hi) / 2
        if expected(mid) > target_gc:
            lo = mid
        else:
            hi = mid
    lam = (lo + hi) / 2
    return [
        [wi * math.exp(-lam * gi) for wi, gi in zip(w, g, strict=True)]
        for w, g in zip(weights, gcs, strict=True)
    ]


def _end_codon_map(
    choices: list[list[str]], edge: int, from_start: bool
) -> tuple[dict[str, list[tuple[str, ...]]], list[int]]:
    """Map each reachable ``edge``-nt end of the encoding to the codons giving it."""
    ncod = -(-edge // 3)
    if ncod > len(choices):
        return {}, []
    idxs = list(range(ncod)) if from_start else list(range(len(choices) - ncod, len(choices)))
    opts = [choices[i] for i in idxs]
    total = 1
    for o in opts:
        total *= len(o)
    if total > 100_000:  # not worth enumerating; rejection sampling will cope
        return {}, []
    out: dict[str, list[tuple[str, ...]]] = {}
    for combo in itertools.product(*opts):
        joined = "".join(combo)
        key = joined[:edge] if from_start else joined[-edge:]
        out.setdefault(key, []).append(combo)
    return out, idxs


def end_capacity(
    peptide: str,
    max_junction_identity: int = DEFAULT_MAX_JUNCTION_IDENTITY,
    min_usage: float = DEFAULT_MIN_CODON_USAGE,
    species: str = CODON_TABLE_SPECIES,
) -> tuple[int, int]:
    """How many members sharing a flank this peptide can be given distinct ends for.

    Returns ``(distinct_5p_ends, distinct_3p_ends)``. This is the hard ceiling on
    the size of a paralog/isoform/ortholog group that
    :func:`diversify_library_linkers` can separate at a junction: a group larger
    than this cannot be given a unique run-through, whatever the sampling does.
    Raise ``max_junction_identity``, or put a non-Gly residue at the cassette
    boundary, to buy more.
    """
    table = synonymous_codons(min_usage=min_usage, species=species)
    choices = [[c for c, _ in table[aa]] for aa in peptide]
    edge = max_junction_identity + 1
    five, _ = _end_codon_map(choices, edge, True)
    three, _ = _end_codon_map(choices, edge, False)
    return len(five), len(three)


@dataclass
class LinkerVariant:
    """One synonymous encoding of a linker, plus the properties it was drawn for."""

    sequence: str
    peptide: str
    gc_content: float
    max_internal_repeat: int
    enzymes: list[str]
    recombinogenic_k: int
    shared_kmers: int = 0
    label: str | None = None
    attempts: int = 0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _prepare_linker_codons(
    peptide: str,
    *,
    enzymes: list[str],
    gc_min: float,
    gc_max: float,
    kmer_policy: str,
    candidates: int,
    min_codon_usage: float,
    species: str,
    fixed_codons: Mapping[int, str] | None,
    pad5: str,
    pad3: str,
) -> tuple[
    dict[int, str],
    list[list[str]],
    list[list[float]],
    float,
    float,
    list[str],
]:
    """Validate ``diversify_linker`` arguments, compute codon choices/weights, and pre-flight ends."""
    unknown = set(enzymes) - set(ENZYME_SITES)
    if unknown:
        raise ValueError(f"Unknown enzyme(s): {sorted(unknown)}. Known: {sorted(ENZYME_SITES)}")
    if "*" in peptide:
        raise ValueError("peptide must not contain a stop codon")
    if not 0.0 <= gc_min <= gc_max <= 1.0:
        raise ValueError(f"Invalid GC window: gc_min={gc_min}, gc_max={gc_max}")
    if kmer_policy not in ("forbid", "minimize"):
        raise ValueError(f"kmer_policy must be 'forbid' or 'minimize', got {kmer_policy!r}")
    if candidates < 1:
        raise ValueError("candidates must be >= 1")

    table = synonymous_codons(min_usage=min_codon_usage, species=species)
    missing = sorted(set(peptide) - set(table))
    if missing:
        raise ValueError(f"No codons for residue(s): {missing}")
    fixed = _check_fixed(peptide, fixed_codons)

    choices = [
        [fixed[i]] if i in fixed else [c for c, _ in table[aa]] for i, aa in enumerate(peptide)
    ]
    usage = [[1.0] if i in fixed else [f for _, f in table[aa]] for i, aa in enumerate(peptide)]
    gcs = [[c.count("G") + c.count("C") for c in opts] for opts in choices]
    reach_lo = sum(min(g) for g in gcs) / (3 * len(peptide)) if peptide else 0.0
    reach_hi = sum(max(g) for g in gcs) / (3 * len(peptide)) if peptide else 0.0
    if reach_lo > gc_max or reach_hi < gc_min:
        raise ValueError(
            f"{peptide!r} can only reach %GC {reach_lo:.2f}-{reach_hi:.2f}, which does "
            f"not meet the requested window {gc_min:.2f}-{gc_max:.2f}. Glycine is GGN, "
            "so Gly-rich linkers have a high GC floor."
        )

    weights = _gc_tilted_weights(
        choices,
        usage,
        (max(gc_min, reach_lo) + min(gc_max, reach_hi)) / 2,
    )
    site_patterns = forbidden_patterns(enzymes)
    for side, pad, opts in (("5'", pad5, choices[0]), ("3'", pad3, choices[-1])):
        if not pad:
            continue
        blocked = [
            c
            for c in opts
            if any(s in (pad + c if side == "5'" else c + pad) for s in site_patterns)
        ]
        if len(blocked) == len(opts):
            raise RuntimeError(
                f"every codon available at the {side} end of {peptide!r} completes a Type IIS "
                f"site against the flanking sequence {pad!r}. No codon choice inside the "
                f"cassette can fix this — domesticate the flanking ORF with domesticate() so "
                f"the {len(pad)} bases at the junction change, then re-run."
            )
    return fixed, choices, weights, reach_lo, reach_hi, site_patterns


def _free_end_samplers(
    peptide: str,
    choices: list[list[str]],
    edge: int,
    max_junction_identity: int,
    avoid_prefixes: set[str],
    avoid_suffixes: set[str],
) -> tuple[
    list[str],
    dict[str, list[tuple[str, ...]]],
    list[int],
    list[str],
    dict[str, list[tuple[str, ...]]],
    list[int],
]:
    """Direct samplers for unclaimed 5'/3' boundary sequences when partners hold ends."""
    free5: list[str] = []
    free3: list[str] = []
    map5: dict[str, list[tuple[str, ...]]] = {}
    idx5: list[int] = []
    map3: dict[str, list[tuple[str, ...]]] = {}
    idx3: list[int] = []
    for side, is_prefix, avoid in (
        ("5'", True, avoid_prefixes),
        ("3'", False, avoid_suffixes),
    ):
        if not avoid:
            continue
        cmap, idxs = _end_codon_map(choices, edge, is_prefix)
        if not cmap:
            continue
        free = sorted(set(cmap) - avoid)
        if not free:
            raise RuntimeError(
                f"all {len(cmap)} reachable {edge}-nt {side} ends of {peptide!r} are "
                f"already taken by same-flank partners. That is the combinatorial "
                f"ceiling, not a sampling failure: raise max_junction_identity "
                f"(currently {max_junction_identity}) or change the residue at the "
                f"cassette's {side} boundary."
            )
        if is_prefix:
            free5, map5, idx5 = free, cmap, idxs
        else:
            free3, map3, idx3 = free, cmap, idxs
    if set(idx5) & set(idx3):  # the two forced ends overlap; fall back to rejection
        return [], {}, [], [], {}, []
    return free5, map5, idx5, free3, map3, idx3


def _linker_failure_message(
    peptide: str,
    max_attempts: int,
    rejected: dict[str, int],
    *,
    gc_min: float,
    gc_max: float,
    reach_lo: float,
    reach_hi: float,
    max_homopolymer: int,
    edge: int,
    max_junction_identity: int,
    max_repeat: int,
) -> str:
    """Diagnostic message naming the dominant rejection cause when sampling exhausts attempts."""
    culprit = max(rejected, key=lambda key: rejected[key])
    breakdown = ", ".join(f"{key}={count}" for key, count in rejected.items() if count)
    advice = {
        "gc": (
            f"every draw fell outside %GC {gc_min:.2f}-{gc_max:.2f}; this peptide can only "
            f"reach {reach_lo:.2f}-{reach_hi:.2f}"
        ),
        "homopolymer": f"max_homopolymer={max_homopolymer} is too tight for this peptide",
        "type_iis": (
            "every draw formed a Type IIS site across a junction. The cassette's first base "
            "is fixed by its first codon — every Gly codon is GGN — so a flank ending in the "
            "five bases that complete a site cannot be rescued by codon choice inside the "
            "cassette. Domesticate the flanking ORF with domesticate() and re-run"
        ),
        "end_taken": (
            f"the {edge}-nt ends still free were all rejected by the other constraints; raise "
            f"max_junction_identity (currently {max_junction_identity}) to widen the choice"
        ),
        "repeat": f"max_repeat={max_repeat} is too tight for a peptide this repetitive",
    }[culprit]
    return (
        f"Could not encode {peptide!r} ({len(peptide)} aa) in {max_attempts} attempts. "
        f"Rejections: {breakdown}. Dominant cause is {culprit!r}: {advice}."
    )


def diversify_linker(
    peptide: str,
    *,
    flank5: str = "",
    flank3: str = "",
    avoid_kmers: set[str] | None = None,
    avoid_prefixes: set[str] | None = None,
    avoid_suffixes: set[str] | None = None,
    fixed_codons: Mapping[int, str] | None = None,
    k: int = DEFAULT_RECOMBINOGENIC_K,
    kmer_policy: str = "forbid",
    candidates: int = 8,
    max_junction_identity: int = DEFAULT_MAX_JUNCTION_IDENTITY,
    enzymes: list[str] | None = None,
    gc_min: float = DEFAULT_LINKER_GC_MIN,
    gc_max: float = DEFAULT_LINKER_GC_MAX,
    max_homopolymer: int = DEFAULT_LINKER_MAX_HOMOPOLYMER,
    max_repeat: int = DEFAULT_MAX_INTERNAL_REPEAT,
    min_codon_usage: float = DEFAULT_MIN_CODON_USAGE,
    species: str = CODON_TABLE_SPECIES,
    label: str | None = None,
    max_attempts: int = 20_000,
    rng: random.Random | None = None,
) -> LinkerVariant:
    """Draw a synonymous DNA encoding of ``peptide`` that avoids shared tracts.

    Rejection sampling over GC-tilted, usage-weighted synonymous codons, in the same style as
    :func:`generate_barcode`: draw, check every constraint, retry; raises if none succeeds.
    Pass ``kmer_policy="minimize"`` to keep the best of ``candidates`` valid draws at library
    scale, ``avoid_prefixes``/``avoid_suffixes`` to prevent shared flanking tracts from running
    through the cassette, and ``fixed_codons`` (from :func:`pin_codons`) to hold tag codons
    constant while recoding only the linkers.
    """
    enzymes = enzymes if enzymes is not None else list(ENZYME_SITES)
    avoid_kmers = avoid_kmers or set()
    avoid_prefixes = avoid_prefixes or set()
    avoid_suffixes = avoid_suffixes or set()
    rng = rng or random.Random()
    pad5, pad3 = flank5.upper()[-5:], flank3.upper()[:5]
    edge = max_junction_identity + 1

    fixed, choices, weights, reach_lo, reach_hi, site_patterns = _prepare_linker_codons(
        peptide,
        enzymes=enzymes,
        gc_min=gc_min,
        gc_max=gc_max,
        kmer_policy=kmer_policy,
        candidates=candidates,
        min_codon_usage=min_codon_usage,
        species=species,
        fixed_codons=fixed_codons,
        pad5=pad5,
        pad3=pad3,
    )
    free5, map5, idx5, free3, map3, idx3 = _free_end_samplers(
        peptide, choices, edge, max_junction_identity, avoid_prefixes, avoid_suffixes
    )

    best: LinkerVariant | None = None
    pool = 0
    rejected = dict.fromkeys(("gc", "homopolymer", "type_iis", "end_taken", "repeat"), 0)

    for attempt in range(1, max_attempts + 1):
        codons = [
            rng.choices(opts, weights=w, k=1)[0] for opts, w in zip(choices, weights, strict=True)
        ]
        for free, cmap, idxs in ((free5, map5, idx5), (free3, map3, idx3)):
            if free:
                for pos, codon in zip(idxs, rng.choice(cmap[rng.choice(free)]), strict=True):
                    codons[pos] = codon
        dna = "".join(codons)
        gc = gc_content(dna)
        if not (gc_min <= gc <= gc_max):
            rejected["gc"] += 1
            continue
        if has_homopolymer_run(dna, max_homopolymer):
            rejected["homopolymer"] += 1
            continue
        if any(p in pad5 + dna + pad3 for p in site_patterns):
            rejected["type_iis"] += 1
            continue
        if (avoid_prefixes and dna[:edge] in avoid_prefixes) or (
            avoid_suffixes and dna[-edge:] in avoid_suffixes
        ):
            rejected["end_taken"] += 1
            continue
        rep = max_internal_repeat(dna)
        if rep > max_repeat:
            rejected["repeat"] += 1
            continue
        shared = len(variable_kmers(dna, k, fixed) & avoid_kmers) if avoid_kmers else 0
        if shared and kmer_policy == "forbid":
            continue

        found = LinkerVariant(
            sequence=dna,
            peptide=peptide,
            gc_content=gc,
            max_internal_repeat=rep,
            enzymes=enzymes,
            recombinogenic_k=k,
            shared_kmers=shared,
            label=label,
            attempts=attempt,
        )
        if shared == 0:
            return found
        if best is None or shared < best.shared_kmers:
            best = found
        pool += 1
        if pool >= candidates:
            return best

    if best is not None:
        return best
    raise RuntimeError(
        _linker_failure_message(
            peptide,
            max_attempts,
            rejected,
            gc_min=gc_min,
            gc_max=gc_max,
            reach_lo=reach_lo,
            reach_hi=reach_hi,
            max_homopolymer=max_homopolymer,
            edge=edge,
            max_junction_identity=max_junction_identity,
            max_repeat=max_repeat,
        )
    )
