"""Library-wide linker diversification and construct junction homology auditing."""

from __future__ import annotations

import random
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field
from typing import Any

from ._constants import (
    DEFAULT_JUNCTION_SEED,
    DEFAULT_MAX_JUNCTION_IDENTITY,
    DEFAULT_RECOMBINOGENIC_K,
    gc_content,
    translate,
)
from ._linkers import (
    LinkerVariant,
    _check_fixed,
    diversify_linker,
    max_internal_repeat,
    variable_kmers,
)


def _common_suffix(a: str, b: str) -> int:
    n = 0
    for x, y in zip(reversed(a), reversed(b), strict=False):
        if x != y:
            break
        n += 1
    return n


def _common_prefix(a: str, b: str) -> int:
    n = 0
    for x, y in zip(a, b, strict=False):
        if x != y:
            break
        n += 1
    return n


def _junction_pairs(
    members: dict[str, tuple[str, str]],
    seed: int,
) -> tuple[dict[tuple[str, str], int], dict[tuple[str, str], int]]:
    """Pairwise flank identity, for pairs that match at least ``seed`` nt.

    Members are bucketed on the ``seed``-mer touching the insertion point and
    compared only within buckets, which keeps this near-linear instead of
    all-pairs. Shorter matches are not recombinogenic on their own.
    """
    buckets: tuple[dict[str, list[str]], dict[str, list[str]]] = ({}, {})
    for name, (f5, f3) in members.items():
        if len(f5) >= seed:
            buckets[0].setdefault(f5[-seed:].upper(), []).append(name)
        if len(f3) >= seed:
            buckets[1].setdefault(f3[:seed].upper(), []).append(name)

    pairs: list[dict[tuple[str, str], int]] = [{}, {}]
    for side, (bucket, fn) in enumerate(
        ((buckets[0], _common_suffix), (buckets[1], _common_prefix))
    ):
        for group in bucket.values():
            for i, a in enumerate(group):
                for b in group[i + 1 :]:
                    m = fn(members[a][side].upper(), members[b][side].upper())
                    pairs[side][(a, b)] = pairs[side][(b, a)] = m
    return pairs[0], pairs[1]


@dataclass
class JunctionHomology:
    """How much sequence a library member shares with its nearest neighbour.

    ``spanning_match`` is the tract a *single* partner contributes on both sides
    of the insertion point at once — the identity that an identical cassette
    encoding would weld into one continuous stretch. That is the quantity that
    sets design priority. ``flank5_match`` and ``flank3_match`` are the best
    one-sided matches, which may be with different partners.
    """

    name: str
    flank5_match: int
    flank3_match: int
    spanning_match: int
    partner: str | None = None

    @property
    def risk(self) -> tuple[int, int]:
        """Sort key, descending: spanning tract first, then worst single side."""
        return (self.spanning_match, max(self.flank5_match, self.flank3_match))

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def junction_homology(
    members: dict[str, tuple[str, str]],
    seed: int = DEFAULT_JUNCTION_SEED,
) -> dict[str, JunctionHomology]:
    """Measure flanking sequence identity around each member's insertion point.

    ``members`` maps a name to ``(flank5, flank3)`` — the sequence immediately
    5' and 3' of where the cassette goes, in that member's own construct.
    Matches shorter than ``seed`` nt adjacent to the junction are reported as 0.
    """
    if seed < 1:
        raise ValueError("seed must be >= 1")
    pair5, pair3 = _junction_pairs(members, seed)

    partners: dict[str, set[str]] = {n: set() for n in members}
    for store in (pair5, pair3):
        for a, b in store:
            partners[a].add(b)

    out: dict[str, JunctionHomology] = {}
    for name in members:
        peers = partners[name]
        best_span, best_partner = 0, None
        for p in peers:
            span = pair5.get((name, p), 0) + pair3.get((name, p), 0)
            if span > best_span:
                best_span, best_partner = span, p
        out[name] = JunctionHomology(
            name=name,
            flank5_match=max((pair5.get((name, p), 0) for p in peers), default=0),
            flank3_match=max((pair3.get((name, p), 0) for p in peers), default=0),
            spanning_match=best_span,
            partner=best_partner,
        )
    return out


@dataclass
class LibraryLinkerPlan:
    """Per-member linker encodings plus the homology analysis that ordered them."""

    variants: dict[str, LinkerVariant]
    homology: dict[str, JunctionHomology]
    flanks: dict[str, tuple[str, str]]
    order: list[str]
    recombinogenic_k: int
    max_junction_identity: int
    seed: int
    peptide: str
    fixed_codons: dict[int, str] = field(default_factory=dict)

    def audit(self) -> dict[str, int]:
        """Recompute, from the issued sequences, what the plan actually achieved.

        Returned as measured worst cases rather than as the requested bounds, so
        a hand-edited or partially reused plan is checked rather than trusted:

        ``shared_core_kmers``
            largest number of wholly-internal k-mers any two cassettes share.
        ``longest_shared_substring``
            longest stretch any two cassettes have in common. This is the
            number to compare against ``recombinogenic_k``; the k-mer count
            above is only a proxy for how much they overlap in total.
        ``junction_runthrough_5`` / ``junction_runthrough_3``
            furthest a shared flanking tract continues into the cassette, over
            every pair of members whose flanks match on that side.
        ``spanning_tract``
            longest single continuous identity between any two members through
            the insertion point: flank + cassette + flank.
        ``max_internal_repeat``
            longest direct repeat inside any one cassette.

        With ``fixed_codons`` the pinned tags are shared by construction, so
        ``longest_shared_substring`` is at least the longest tag; the k-mer count
        excludes windows wholly inside them, as the draw did.
        """
        pair5, pair3 = _junction_pairs(self.flanks, self.seed)
        seq = {n: v.sequence for n, v in self.variants.items()}

        islands = 0
        seen: list[set[str]] = []
        for name in self.order:
            km = variable_kmers(seq[name], self.recombinogenic_k, self.fixed_codons)
            for other in seen:
                islands = max(islands, len(km & other))
            seen.append(km)

        # Longest substring any two cassettes share, found by bisecting on
        # length with one k-mer dictionary per probe — exact, and far cheaper
        # than comparing all pairs.
        def any_shared(width: int) -> bool:
            pool: set[str] = set()
            for s in seq.values():
                sub = {s[i : i + width] for i in range(len(s) - width + 1)}
                if sub & pool:
                    return True
                pool |= sub
            return False

        lo, hi = 0, min(len(s) for s in seq.values())
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if any_shared(mid):
                lo = mid
            else:
                hi = mid - 1
        longest_shared = lo

        run5 = run3 = span = 0
        for (a, b), flank in pair5.items():
            core = _common_prefix(seq[a], seq[b])
            run5 = max(run5, core)
            if core < max(len(seq[a]), len(seq[b])):  # tract terminates inside the cassette
                span = max(span, flank + core)
            else:  # cassette identical end to end; tract continues into flank3
                span = max(span, flank + core + pair3.get((a, b), 0))
        for (a, b), flank in pair3.items():
            core = _common_suffix(seq[a], seq[b])
            run3 = max(run3, core)
            if core < max(len(seq[a]), len(seq[b])):  # tract terminates inside the cassette
                span = max(span, flank + core)
            else:  # cassette identical end to end; tract continues into flank5
                span = max(span, flank + core + pair5.get((a, b), 0))

        return {
            "members": len(self.variants),
            "distinct_encodings": len({v.sequence for v in self.variants.values()}),
            "shared_core_kmers": islands,
            "longest_shared_substring": longest_shared,
            "junction_runthrough_5": run5,
            "junction_runthrough_3": run3,
            "spanning_tract": span,
            "max_internal_repeat": max(v.max_internal_repeat for v in self.variants.values()),
        }

    def to_rows(self) -> list[dict[str, Any]]:
        """One flat record per member, for writing to TSV."""
        rows = []
        for name in self.order:
            v, h = self.variants[name], self.homology[name]
            rows.append(
                {
                    "member": name,
                    "linker_dna": v.sequence,
                    "linker_aa": v.peptide,
                    "gc_content": round(v.gc_content, 4),
                    "max_internal_repeat": v.max_internal_repeat,
                    "draw_attempts": v.attempts,
                    "flank5_match": h.flank5_match,
                    "flank3_match": h.flank3_match,
                    "spanning_match": h.spanning_match,
                    "nearest_member": h.partner or "",
                }
            )
        return rows


def diversify_library_linkers(
    members: dict[str, tuple[str, str]],
    peptide: str,
    *,
    k: int = DEFAULT_RECOMBINOGENIC_K,
    seed: int = DEFAULT_JUNCTION_SEED,
    max_junction_identity: int = DEFAULT_MAX_JUNCTION_IDENTITY,
    kmer_policy: str = "minimize",
    rng: random.Random | None = None,
    existing: dict[str, str] | None = None,
    fixed_codons: Mapping[int, str] | None = None,
    **linker_kwargs: Any,
) -> LibraryLinkerPlan:
    """Issue one distinct cassette encoding per library member.

    Members are served in descending order of flanking homology, so the ones
    with the least sequence of their own to interrupt a shared tract choose from
    an empty space and the already-distinct ones take what is left. Each issued
    encoding must share no wholly-internal ``k``-mer with any other member, and
    must diverge from every same-flank partner within ``max_junction_identity``
    nt of each junction.

    ``members`` maps a name to ``(flank5, flank3)`` — the sequence either side of
    the insertion point in that member's own construct. Supply at least ``k`` nt
    of each so junction homology can be measured; 150 nt is ample.

    ``existing`` pins encodings that have already been issued: pass
    ``{name: dna}`` and those members keep exactly that sequence, while the rest
    are drawn around them. **Use it whenever a member is added to a library whose
    constructs are already built.** Without it every call re-derives the whole
    set, and because members are served in risk order, inserting one changes the
    order and the accumulated k-mer pool — so previously issued encodings come
    back different. Eight built cassettes plus two new members re-issued seven of
    the eight. A re-issued encoding silently diverges the design file from the
    DNA already in a freezer.

    ``fixed_codons`` (from :func:`pin_codons`) holds those residues on one encoding in
    every newly drawn member, so only the rest of the peptide varies. Pinned
    ``existing`` encodings are exempt: an already-built construct keeps whatever
    codons it was built with.

    Pinned sequences are not re-checked against the flank and enzyme constraints
    they were originally drawn under; they seed the k-mer pool and the junction
    exclusions so the *new* members avoid them. Call :meth:`LibraryLinkerPlan.audit`
    to measure what the combined set actually achieves.

    Raises ``RuntimeError`` naming the member that could not be satisfied, so a
    failure says which construct exhausted the space rather than only that
    something did. Check the result with :meth:`LibraryLinkerPlan.audit`.
    """
    pinned = dict(existing or {})
    stray = sorted(set(pinned) - set(members))
    if stray:
        raise ValueError(
            f"existing names are not members, so their flanks are unknown and the "
            f"new draws cannot avoid their junctions: {stray}"
        )
    for name, dna in pinned.items():
        if translate(dna) != peptide:
            raise ValueError(
                f"{name}: existing encoding translates to a different peptide than "
                f"the one being issued, so it is not a synonymous variant of it"
            )

    rng = rng or random.Random()
    fixed = _check_fixed(peptide, fixed_codons)
    homology = junction_homology(members, seed=seed)
    pair5, pair3 = _junction_pairs(members, seed)
    edge = max_junction_identity + 1

    issued_kmers: set[str] = set()
    variants: dict[str, LinkerVariant] = {}
    for name, dna in pinned.items():
        variants[name] = LinkerVariant(
            sequence=dna,
            peptide=peptide,
            gc_content=gc_content(dna),
            max_internal_repeat=max_internal_repeat(dna),
            enzymes=list(linker_kwargs.get("enzymes") or []),
            recombinogenic_k=k,
            label=name,
        )
        issued_kmers |= variable_kmers(dna, k, fixed)

    # Only undrawn members are ordered and served; a pinned one is never redrawn,
    # which is what makes the result stable as the library grows.
    order = sorted(
        (n for n in members if n not in pinned),
        key=lambda n: homology[n].risk,
        reverse=True,
    )
    for name in order:
        f5, f3 = members[name]
        taken5 = {variants[p].sequence[:edge] for p in variants if (name, p) in pair5}
        taken3 = {variants[p].sequence[-edge:] for p in variants if (name, p) in pair3}
        try:
            var = diversify_linker(
                peptide,
                flank5=f5,
                flank3=f3,
                avoid_kmers=issued_kmers,
                kmer_policy=kmer_policy,
                avoid_prefixes=taken5,
                avoid_suffixes=taken3,
                fixed_codons=fixed,
                k=k,
                max_junction_identity=max_junction_identity,
                label=name,
                rng=rng,
                **linker_kwargs,
            )
        except (RuntimeError, ValueError) as exc:
            raise RuntimeError(
                f"{name}: ran out of encoding space after {len(variants)} of "
                f"{len(members)} members were issued (spanning flank homology "
                f"{homology[name].spanning_match} nt with "
                f"{homology[name].partner or 'no partner'}; {len(taken5)} prefixes "
                f"and {len(taken3)} suffixes already taken by its own partners). {exc}"
            ) from exc
        variants[name] = var
        issued_kmers |= variable_kmers(var.sequence, k, fixed)

    return LibraryLinkerPlan(
        variants=variants,
        homology=homology,
        flanks=dict(members),
        order=list(pinned) + order,
        recombinogenic_k=k,
        max_junction_identity=max_junction_identity,
        seed=seed,
        peptide=peptide,
        fixed_codons=fixed,
    )
