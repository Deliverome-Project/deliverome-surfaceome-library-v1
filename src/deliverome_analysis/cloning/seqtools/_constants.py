"""Genetic code, restriction enzyme sites, default parameters, and sequence utilities."""

from __future__ import annotations

import os
from typing import cast

GENETIC_CODE: dict[str, str] = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

# Type IIS enzymes whose recognition sites we scrub. Values are the 5'->3'
# recognition sequence; both strands are checked via the reverse complement.
ENZYME_SITES: dict[str, str] = {
    "BbsI": "GAAGAC",  # BpiI isoschizomer
    "Esp3I": "CGTCTC",  # BsmBI isoschizomer
    "BsaI": "GGTCTC",
}

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq: str) -> str:
    """Reverse complement of an uppercase DNA string."""
    return seq.translate(_COMPLEMENT)[::-1]


GENBANK_ANNOTATION_WIDTH = 68


def overlong_genbank_words(text: str, width: int = GENBANK_ANNOTATION_WIDTH) -> list[str]:
    """Words in `text` too long for the GenBank writer to wrap within 80 columns.

    Call this on a provenance note before assigning it to ``record.annotations``.
    An empty list means every line of the written record stays within the GenBank
    column convention. Biopython itself still writes an over-long word, so this
    guards file portability, not loss of the text.
    """
    return [w for w in text.split() if len(w) > width]


def forbidden_patterns(enzymes: list[str]) -> list[str]:
    """Both-strand recognition patterns for the requested enzymes."""
    pats: list[str] = []
    for name in enzymes:
        site = ENZYME_SITES[name]
        pats.append(site)
        rc = reverse_complement(site)
        if rc != site:
            pats.append(rc)
    return pats


def split_codons(cds: str) -> list[str]:
    """Split an in-frame CDS into codons, validating length."""
    cds = cds.upper()
    if len(cds) % 3 != 0:
        raise ValueError(f"CDS length {len(cds)} is not a multiple of 3")
    return [cds[i : i + 3] for i in range(0, len(cds), 3)]


def translate(cds: str) -> str:
    """Translate an in-frame CDS to a one-letter protein string."""
    return "".join(GENETIC_CODE[c] for c in split_codons(cds))


def read_fasta(path: str | os.PathLike[str]) -> list[tuple[str, str]]:
    """``[(header, sequence), ...]`` in file order: whole header without ``>``, case kept.

    Duplicate headers are kept, so a caller that needs unique ids uses :func:`fasta_by_id`.
    Sequence lines are stripped and joined; text before the first header is ignored.
    """
    out: list[tuple[str, str]] = []
    header: str | None = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh.read().splitlines():
            if line.startswith(">"):
                if header is not None:
                    out.append((header, "".join(buf)))
                header, buf = line[1:], []
            elif header is not None:
                buf.append(line.strip())
    if header is not None:
        out.append((header, "".join(buf)))
    return out


def fasta_id(header: str) -> str:
    """A FASTA record's id: the header up to the first ``|`` or whitespace."""
    return (header.split("|")[0].split() or [""])[0]


def fasta_by_id(path: str | os.PathLike[str]) -> dict[str, str]:
    """``{id: sequence}`` keyed by :func:`fasta_id`, case kept; a repeated id raises ``ValueError``."""
    out: dict[str, str] = {}
    for header, seq in read_fasta(path):
        key = fasta_id(header)
        if key in out:
            raise ValueError(f"{path}: duplicate FASTA id {key}")
        out[key] = seq
    return out


def common_suffix(a: str, b: str) -> int:
    """Length of the longest common suffix of two sequences.

    The swap-tract measure: how far a template switch just before the barcode can run back
    into two inserts without changing either.
    """
    n = 0
    while n < min(len(a), len(b)) and a[-1 - n] == b[-1 - n]:
        n += 1
    return n


def gc_content(seq: str) -> float:
    """Fraction of G/C bases (0-1)."""
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)


def find_sites(seq: str, enzymes: list[str]) -> list[tuple[str, str, int]]:
    """Return ``(enzyme, strand, 0-based position)`` for every recognition site.

    ``strand`` is ``"+"`` when the forward recognition sequence matches and
    ``"-"`` when its reverse complement matches.
    """
    hits: list[tuple[str, str, int]] = []
    for name in enzymes:
        site = ENZYME_SITES[name]
        rc = reverse_complement(site)
        for pattern, strand in ((site, "+"), (rc, "-")):
            if strand == "-" and rc == site:
                continue
            start = 0
            while True:
                idx = seq.find(pattern, start)
                if idx == -1:
                    break
                hits.append((name, strand, idx))
                start = idx + 1
    return sorted(hits, key=lambda h: h[2])


CODON_TABLE_SPECIES = "h_sapiens"  # python_codon_tables key for Homo sapiens

# %GC window + homopolymer convention: matches the 35-65% / 50-nt-window
# rule used for the COMBINE domain-library synthesis (Moon, Herschl et al.,
# Nat Commun 2024) — see the follow-up note in PR #10 for the source.
DEFAULT_GC_MIN = 0.35
DEFAULT_GC_MAX = 0.65
DEFAULT_GC_WINDOW = 50
# Longest allowed run (forbids runs of 6+). Looser than the barcode
# generator's max_homopolymer=2: a barcode is synthetic and fully free to
# avoid any repeat, but a real protein's amino acid sequence can force short
# homopolymers regardless of codon choice (e.g. adjacent Lys/Asn codons
# share an "AA" prefix) — max_homopolymer=3 (forbid 4+) proved infeasible on
# real genes (e.g. TFRC) as a hard constraint; 5 solves cleanly in practice.
DEFAULT_MAX_HOMOPOLYMER = 5
DEFAULT_KMER_UNIQUENESS_K = 9


DEFAULT_BARCODE_AVOID_MOTIFS: tuple[str, ...] = (
    "AATAAA",  # canonical polyA signal - don't create one inside a barcode
)


DEFAULT_RECOMBINOGENIC_K = 20
"""Shared-tract length treated as recombinogenic.

RecA-dependent homologous recombination in *E. coli* needs a minimal efficient
processing segment in the low tens of bp and climbs steeply above it; retroviral
strand transfer is promoted by shorter tracts still. 20 nt is a deliberately
conservative working threshold for both, not a measured constant — lower it for
a more aggressive design, raise it if the constraint proves infeasible.
"""

DEFAULT_MAX_JUNCTION_IDENTITY = 8
"""How far a cassette may stay identical to a same-flank partner's, per junction.

The reachable floor is set by the codon structure at the cassette's own ends,
not by this number: with Gly at the boundary there are only ``4 ** (n // 3)``
distinct n-nt prefixes, so 8 affords 64 — enough to separate the paralog pairs
and small ortholog groups seen in practice, and not enough for a large family.
:meth:`LibraryLinkerPlan.audit` reports what was actually achieved.
"""

DEFAULT_MIN_CODON_USAGE = 0.10
"""Drop synonymous codons rarer than this fraction of their amino acid's usage.

Diversity is worth nothing if it is bought with codons the host translates
badly. The most frequent codon for an amino acid is always retained even if it
falls below the threshold, so the table can never be emptied.
"""

DEFAULT_LINKER_MAX_HOMOPOLYMER = 4
DEFAULT_MAX_INTERNAL_REPEAT = 9
DEFAULT_JUNCTION_SEED = 12
# Glycine codons are all GGN, so a Gly-rich linker has a hard %GC floor near
# 0.60 that no codon choice can go under (GGGGS bottoms out at 9/15). The
# window below brackets what is reachable for a whole cassette; the generic
# DEFAULT_GC_MIN/MAX used for entire CDSs is infeasible for a bare GS block.
# Call achievable_gc() before tightening either bound.
DEFAULT_LINKER_GC_MIN = 0.45
DEFAULT_LINKER_GC_MAX = 0.70


def codon_usage(species: str = CODON_TABLE_SPECIES) -> dict[str, dict[str, float]]:
    """Relative synonymous codon usage, as ``{amino_acid: {codon: fraction}}``."""
    import python_codon_tables

    return cast(dict[str, dict[str, float]], python_codon_tables.get_codons_table(species))


def synonymous_codons(
    min_usage: float = DEFAULT_MIN_CODON_USAGE,
    species: str = CODON_TABLE_SPECIES,
) -> dict[str, list[tuple[str, float]]]:
    """``{amino_acid: [(codon, usage_fraction), ...]}``, rare codons removed.

    The most frequent codon for each amino acid is kept unconditionally, so
    every amino acid retains at least one option however high ``min_usage`` is.
    """
    table = codon_usage(species)
    out: dict[str, list[tuple[str, float]]] = {}
    for aa, codons in table.items():
        ranked = sorted(codons.items(), key=lambda kv: kv[1], reverse=True)
        kept = [(c, f) for c, f in ranked if f >= min_usage] or ranked[:1]
        out[aa] = kept
    return out
