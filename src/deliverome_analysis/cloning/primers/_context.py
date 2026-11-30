"""Template binding, vector homology, miRNA seed sites, and primer/pair reports."""

from __future__ import annotations

import itertools
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from deliverome_analysis.cloning.primers._thermo import (
    Structure,
    _clean,
    anneal_temp,
    cross_dimer,
    end_stability,
    hairpin,
    longest_palindrome,
    neb_tm,
    primer3_tm,
    self_dimer,
)
from deliverome_analysis.cloning.seqtools import gc_content, reverse_complement

# --------------------------------------------------------------------------- #
# Template binding
# --------------------------------------------------------------------------- #


@dataclass
class BindingSite:
    strand: str  # "+" if the primer matches the plus strand as written
    start: int  # 1-based inclusive, on the plus strand
    end: int
    mismatches: int
    three_prime_intact: bool


def find_binding_sites(
    primer: str,
    template: str,
    circular: bool = True,
    max_mismatches: int = 3,
    anchor: int = 5,
) -> list[BindingSite]:
    """Every site where ``primer`` could anneal, on both strands.

    ``three_prime_intact`` records whether the extendable 3' ``anchor`` bases
    match perfectly; a site with a mismatched 3' terminus will not prime, so a
    hit without it is not a specificity problem.
    """
    p = _clean(primer)
    ref = _clean(template)
    n = len(ref)
    scan = ref + ref[: len(p) - 1] if circular else ref
    sites: list[BindingSite] = []
    for strand in ("+", "-"):
        query = p if strand == "+" else reverse_complement(p)
        for i in range(n if circular else n - len(query) + 1):
            window = scan[i : i + len(query)]
            if len(window) < len(query):
                continue
            mm = sum(1 for x, y in zip(window, query, strict=True) if x != y)
            if mm > max_mismatches:
                continue
            if strand == "+":
                intact = query[-anchor:] == window[-anchor:]
            else:
                intact = query[:anchor] == window[:anchor]
            sites.append(BindingSite(strand, i + 1, (i + len(query) - 1) % n + 1, mm, intact))
    return sites


def amplicons(
    fwd: str, rev: str, template: str, circular: bool = True, max_length: int = 20000
) -> list[tuple[int, int, int]]:
    """``(start, end, length)`` for every product the pair makes on a template."""
    ref = _clean(template)
    n = len(ref)
    f_sites = [s for s in find_binding_sites(fwd, ref, circular) if s.mismatches == 0]
    r_sites = [s for s in find_binding_sites(rev, ref, circular) if s.mismatches == 0]
    out = []
    for f, r in itertools.product(f_sites, r_sites):
        if f.strand != "+" or r.strand != "-":
            continue
        length = (r.end - f.start) % n + 1
        if 0 < length <= max_length:
            out.append((f.start, r.end, length))
    return sorted(out, key=lambda t: t[2])


# --------------------------------------------------------------------------- #
# Vector homology and miRNA seed sites
# --------------------------------------------------------------------------- #

_REPO_ROOT = Path(__file__).resolve().parents[4]

#: TargetScanHuman 8.0 seed target sites, tier-annotated. It lives under the
#: s1e2 experiment for historical reasons -- it was generated there and has
#: three callers now. Relocating it to package data is a sensible follow-up;
#: until then this mirrors the repo-root convention used by env and plotting.
MIRNA_SEED_TSV = _REPO_ROOT / "library/l1/vector-design/mirna_seed_sites.tsv"

#: Tiers worth excluding by default. "poorly_conserved" and "unassigned" are
#: numerous and weakly supported; screening on them rejects almost everything.
DEFAULT_SEED_TIERS = frozenset({"broadly_conserved", "conserved"})


@dataclass
class SeedHit:
    site: str  # the 7mer target site found
    family: str  # the miRNA family's seed, as RNA
    tier: str
    position: int  # 1-based, within the scanned sequence


def load_mirna_seed_sites(
    tiers: frozenset[str] | set[str] = DEFAULT_SEED_TIERS,
    path: Path | None = None,
) -> dict[str, set[tuple[str, str]]]:
    """``{7mer target site: {(miRNA family, tier)}}`` for the requested tiers."""
    table = path or MIRNA_SEED_TSV
    if not table.exists():
        raise FileNotFoundError(f"{table} not found; regenerate it with s1e2 barcode_design.py")
    sites: dict[str, set[tuple[str, str]]] = {}
    for line in table.read_text().splitlines():
        if line.startswith(("#", "target_site")) or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 3 and parts[2] in tiers:
            sites.setdefault(parts[0], set()).add((parts[1], parts[2]))
    return sites


def transcript_seed_sites(
    sequence: str,
    tiers: frozenset[str] | set[str] = DEFAULT_SEED_TIERS,
    sites: dict[str, set[tuple[str, str]]] | None = None,
) -> list[SeedHit]:
    """miRNA seed target sites in a transcribed sequence.

    **Pass the plus strand of the construct, not a primer.** A seed site acts on
    the transcript, so it only means anything read in the transcribed
    orientation. Scanning a reverse primer's own sequence reads the minus strand
    and invents hits that do not exist -- which is exactly the mistake this
    function exists to stop someone repeating.

    For a primer pair, scan the amplicon's plus-strand span once rather than the
    two primers, and compare against the same span before the change so that
    pre-existing sites are not attributed to it.
    """
    table = sites if sites is not None else load_mirna_seed_sites(tiers)
    s = _clean(sequence)
    return [
        SeedHit(s[i : i + 7], family, tier, i + 1)
        for i in range(len(s) - 6)
        for family, tier in sorted(table.get(s[i : i + 7], ()))
    ]


@dataclass
class VectorHomology:
    """How much of a primer is echoed elsewhere in its own template."""

    longest_shared: int  # longest k-mer of the primer found in the template
    shared_sequence: str
    copies: int  # occurrences of that k-mer, both strands
    extra_copies: int  # copies beyond the primer's own intended site

    @property
    def concerning(self) -> bool:
        """A second copy is a mispriming and recombination risk.

        Long direct repeats in a lentiviral construct also template the
        recombination that swaps barcodes between ORFs, so this is worth
        knowing for the vector and not only for the PCR.
        """
        return self.extra_copies > 0 and self.longest_shared >= 12


def vector_homology(
    primer: str, template: str, min_k: int = 8, expected_sites: int = 1
) -> VectorHomology:
    """Longest stretch of ``primer`` that occurs anywhere in ``template``.

    ``expected_sites`` is how many times the primer is supposed to bind; copies
    beyond that are the risk. Pass 0 for a handle that is not yet installed.
    """
    p, ref = _clean(primer), _clean(template)

    def occurrences(sub: str) -> int:
        total = 0
        for pattern in {sub, reverse_complement(sub)}:
            start = 0
            while (idx := ref.find(pattern, start)) != -1:
                total += 1
                start = idx + 1
        return total

    for k in range(len(p), min_k - 1, -1):
        for i in range(len(p) - k + 1):
            sub = p[i : i + k]
            n = occurrences(sub)
            if n:
                return VectorHomology(k, sub, n, max(0, n - expected_sites))
    return VectorHomology(0, "", 0, 0)


# --------------------------------------------------------------------------- #
# Reports
# --------------------------------------------------------------------------- #


@dataclass
class PrimerReport:
    name: str
    sequence: str
    length: int
    gc_percent: float
    tm_c: float  # NEB-equivalent, the number the lab quotes
    tm_primer3_c: float  # primer3's own Tm, as a divergence check
    product: str
    hairpin: Structure
    self_dimer: Structure
    self_end_stability: Structure
    palindrome_length: int
    palindrome_seq: str
    palindrome_pos: int
    binding_sites: list[BindingSite] = field(default_factory=list)
    homology: VectorHomology | None = None

    def concerns(self) -> list[str]:
        """Flags worth a human look. Empty means nothing tripped a threshold."""
        out: list[str] = []
        if self.self_dimer.concerning:
            out.append(
                f"self-dimer {self.self_dimer.dg:.1f} kcal/mol "
                f"(structure Tm {self.self_dimer.tm:.0f} degC)"
            )
        if self.self_end_stability.found and self.self_end_stability.dg <= -5:
            out.append(
                f"3'-end self-stability {self.self_end_stability.dg:.1f} kcal/mol "
                f"(Tm {self.self_end_stability.tm:.0f} degC)"
            )
        if self.hairpin.found and self.hairpin.dg <= -3:
            out.append(f"hairpin {self.hairpin.dg:.1f} kcal/mol")
        if self.palindrome_length >= 6:
            out.append(f"{self.palindrome_length} bp palindrome {self.palindrome_seq}")
        if not 40 <= self.gc_percent <= 65:
            out.append(f"GC {self.gc_percent:.0f}%")
        if self.sequence[-1] not in "GC":
            out.append("no 3' G/C clamp")
        if abs(self.tm_c - self.tm_primer3_c) > 8:
            out.append(
                f"NEB and primer3 Tm disagree by {abs(self.tm_c - self.tm_primer3_c):.0f} degC"
            )
        perfect = [s for s in self.binding_sites if s.mismatches == 0]
        if self.binding_sites and len(perfect) != 1:
            out.append(f"{len(perfect)} perfect sites on the template")
        if self.homology is not None and self.homology.concerning:
            h = self.homology
            out.append(
                f"{h.longest_shared} nt ({h.shared_sequence}) recurs "
                f"{h.extra_copies}x elsewhere in the template"
            )
        return out


def check_primer(
    sequence: str,
    name: str = "primer",
    product: str = "Q5",
    template: str | None = None,
    circular: bool = True,
) -> PrimerReport:
    """Full check of one primer. Thermodynamics from primer3, Tm from NEB."""
    s = _clean(sequence)
    pal_len, pal_seq, pal_pos = longest_palindrome(s)
    return PrimerReport(
        name=name,
        sequence=s,
        length=len(s),
        gc_percent=gc_content(s) * 100,
        tm_c=neb_tm(s, product),
        tm_primer3_c=primer3_tm(s),
        product=product,
        hairpin=hairpin(s),
        self_dimer=self_dimer(s),
        self_end_stability=end_stability(s, s),
        palindrome_length=pal_len,
        palindrome_seq=pal_seq,
        palindrome_pos=pal_pos,
        binding_sites=find_binding_sites(s, template, circular) if template else [],
        homology=vector_homology(s, template) if template else None,
    )


@dataclass
class PairReport:
    forward: PrimerReport
    reverse: PrimerReport
    tm_difference: float
    anneal_c: float
    anneal_at_ceiling: bool
    cross_dimer: Structure
    cross_end_stability: Structure
    products: list[tuple[int, int, int]] = field(default_factory=list)
    amplicon_seed_sites: list[SeedHit] = field(default_factory=list)

    def concerns(self) -> list[str]:
        out = [f"forward: {c}" for c in self.forward.concerns()]
        out += [f"reverse: {c}" for c in self.reverse.concerns()]
        if self.tm_difference > 5:
            out.append(f"Tm difference {self.tm_difference:.0f} degC exceeds NEB's 5 degC limit")
        if self.anneal_at_ceiling:
            out.append(
                "annealing temperature is NEB's 72 degC ceiling, not a match - "
                "no headroom to raise stringency"
            )
        if self.cross_dimer.concerning:
            out.append(
                f"cross-dimer {self.cross_dimer.dg:.1f} kcal/mol "
                f"(structure Tm {self.cross_dimer.tm:.0f} degC)"
            )
        if self.cross_end_stability.found and self.cross_end_stability.dg <= -5:
            out.append(f"3'-end cross-stability {self.cross_end_stability.dg:.1f} kcal/mol")
        if self.products and len(self.products) != 1:
            out.append(f"{len(self.products)} products on the template")
        if self.amplicon_seed_sites:
            families = sorted({h.family for h in self.amplicon_seed_sites})
            out.append(
                f"{len(self.amplicon_seed_sites)} conserved miRNA seed site(s) in the "
                f"amplicon ({', '.join(families)}) - compare against the same span "
                f"before any edit, most are pre-existing"
            )
        return out

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _amplicon_seeds(
    forward: str, reverse: str, template: str | None, circular: bool
) -> list[SeedHit]:
    """Seed sites in the amplicon, read on the plus strand.

    Scanning here rather than on the two primers is deliberate: a seed site acts
    on the transcript, so it is only meaningful in the transcribed orientation,
    and a reverse primer's own sequence is the wrong strand.
    """
    if not template:
        return []
    products = amplicons(forward, reverse, template, circular)
    if len(products) != 1:
        return []
    start, end, _ = products[0]
    ref = _clean(template)
    span = ref[start - 1 : end] if start <= end else ref[start - 1 :] + ref[:end]
    try:
        return transcript_seed_sites(span)
    except FileNotFoundError:
        return []


def check_pair(
    forward: str,
    reverse: str,
    template: str | None = None,
    product: str = "Q5",
    circular: bool = True,
    fwd_name: str = "fwd",
    rev_name: str = "rev",
) -> PairReport:
    """Full check of a primer pair, including products on a template."""
    f = check_primer(forward, fwd_name, product, template, circular)
    r = check_primer(reverse, rev_name, product, template, circular)
    ta, capped = anneal_temp(forward, reverse, product)
    return PairReport(
        forward=f,
        reverse=r,
        tm_difference=abs(f.tm_c - r.tm_c),
        anneal_c=ta,
        anneal_at_ceiling=capped,
        cross_dimer=cross_dimer(forward, reverse),
        cross_end_stability=end_stability(forward, reverse),
        products=amplicons(forward, reverse, template, circular) if template else [],
        amplicon_seed_sites=_amplicon_seeds(forward, reverse, template, circular),
    )
