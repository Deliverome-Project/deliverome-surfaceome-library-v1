"""Primer checks: NEB-equivalent Tm, secondary structure, binding sites, BLAST.

Why this exists
---------------
Checking a primer by hand means opening NEB's Tm calculator in a browser,
eyeballing IDT OligoAnalyzer for dimers, and running a BLAST — three tools, no
record of what was checked, and nothing a reviewer can rerun. This module does
all three from one call and returns a dataclass that serialises, so the check
lands in the experiment folder alongside the sequences it cleared.

Tm
--
``neb_tm`` reproduces NEB's Tm calculator offline. NEB computes Tm client-side
with the SantaLucia (1998) unified nearest-neighbour set (initiation
dH 0.2 kcal/mol, dS -5.7 cal/mol/K, symmetry dS -1.4, terminal-AT penalty)
followed by the Owczarzy (2008) salt correction, using a per-buffer monovalent
salt equivalent and a per-product primer concentration. Both tables are read
off NEB's own ``tmcalculatordata.json`` and reproduced in
``NEB_BUFFER_SALT_MM`` / ``NEB_PRODUCT_CT_NM``.

The Q5 buffer's 150 mM is the single parameter that matters most: running the
same nearest-neighbour model at a textbook 50 mM puts every Q5 primer about
11 degC low, which is large enough to change an annealing temperature decision.

``tests/test_primers.py`` pins this implementation against values read from
NEB's web calculator, so a drift in either direction fails CI rather than
quietly moving a Tm.

**Q5 only.** NEB selects a Tm method per product group and quarters the primer
concentration for Phusion, so method 4 is not a general answer -- applied to
Phusion it reads about 8 degC high. Products outside the validated Q5 family
raise rather than return an unchecked number; ``UNSUPPORTED_PRODUCTS`` says what
each would need.

Dimers and hairpins
-------------------
All secondary-structure energies come from primer3's ``ntthal`` engine via
``primer3-py`` -- a full thermodynamic alignment with gaps and loops, which is
the same calculation IDT's OligoAnalyzer reports. ``PRIMER3_CONDITIONS`` pins
the reaction to 150 mM monovalent, 0.2 mM dNTP and 500 nM primer so the numbers
correspond to a Q5 reaction; primer3's own defaults are 50 mM / 50 nM and read
several kcal/mol different.

``self_dimer`` and ``cross_dimer`` give the most stable duplex overall;
``end_stability`` gives the 3'-end configuration, which is the one that extends
into primer-dimer product rather than merely sequestering primer. Each returns
the structure's own melting temperature alongside dG, which is what decides
whether it is populated at the annealing temperature -- a -13 kcal/mol dimer
whose structure melts at 38 degC is not present during a 68 degC anneal.

Vector context
--------------
``vector_homology`` reports the longest stretch of a primer that recurs anywhere
in its own template. A second copy is a mispriming risk, and in a lentiviral
construct a long direct repeat also templates the recombination that swaps
barcodes between ORFs, so it matters for the vector and not only the PCR. It
runs automatically whenever ``check_primer`` is given a template.

``transcript_seed_sites`` reports conserved miRNA seed target sites, from the
TargetScanHuman table under s1e2. Seeds act on the transcript, so the scan is
only meaningful on the plus strand -- ``check_pair`` therefore scans the
amplicon span rather than the two primers, and a reverse primer's own sequence
is the wrong strand. Most sites in a real construct are pre-existing, so compare
a proposed edit against the same span before it.

Specificity
-----------
``blast_primers`` submits to NCBI and ``summarise_blast`` reduces the report to
3'-anchored matches, since an alignment that stops short of the 3' terminus
cannot be extended. ``genomic_amplicon_risk`` then does what Primer-BLAST does
and this module's per-primer view cannot: pairs up forward and reverse hits on
the same subject in the correct orientation and within a plausible distance, so
an off-target *product* is caught rather than just an off-target site.
"""

from __future__ import annotations

from deliverome_analysis.cloning.primers._blast import (
    _STRUCTURE_ACCESSION,
    BLAST_URL,
    BlastSummary,
    GenomicAmplicon,
    _format_pair,
    blast_primers,
    genomic_amplicon_risk,
    is_structure_entry,
    main,
    parse_blast_text,
    summarise_blast,
    three_prime_run,
)
from deliverome_analysis.cloning.primers._context import (
    _REPO_ROOT,
    DEFAULT_SEED_TIERS,
    MIRNA_SEED_TSV,
    BindingSite,
    PairReport,
    PrimerReport,
    SeedHit,
    VectorHomology,
    _amplicon_seeds,
    amplicons,
    check_pair,
    check_primer,
    find_binding_sites,
    load_mirna_seed_sites,
    transcript_seed_sites,
    vector_homology,
)
from deliverome_analysis.cloning.primers._thermo import (
    _VALID,
    INIT_DH,
    INIT_DS,
    NEB_ANNEAL_CEILING_C,
    NEB_BUFFER_SALT_MM,
    NEB_PRODUCTS,
    NN,
    PRIMER3_CONDITIONS,
    R_CAL,
    SYMMETRY_DS,
    TERM_AT_DH,
    TERM_AT_DS,
    UNSUPPORTED_PRODUCTS,
    Structure,
    _clean,
    _owczarzy_monovalent,
    _primer3,
    _structure,
    anneal_temp,
    cross_dimer,
    end_stability,
    hairpin,
    longest_palindrome,
    neb_tm,
    nn_thermodynamics,
    primer3_tm,
    self_dimer,
)

__all__ = [
    "BLAST_URL",
    "DEFAULT_SEED_TIERS",
    "INIT_DH",
    "INIT_DS",
    "MIRNA_SEED_TSV",
    "NEB_ANNEAL_CEILING_C",
    "NEB_BUFFER_SALT_MM",
    "NEB_PRODUCTS",
    "NN",
    "PRIMER3_CONDITIONS",
    "R_CAL",
    "SYMMETRY_DS",
    "TERM_AT_DH",
    "TERM_AT_DS",
    "UNSUPPORTED_PRODUCTS",
    "_REPO_ROOT",
    "_STRUCTURE_ACCESSION",
    "_VALID",
    "BindingSite",
    "BlastSummary",
    "GenomicAmplicon",
    "PairReport",
    "PrimerReport",
    "SeedHit",
    "Structure",
    "VectorHomology",
    "_amplicon_seeds",
    "_clean",
    "_format_pair",
    "_owczarzy_monovalent",
    "_primer3",
    "_structure",
    "amplicons",
    "anneal_temp",
    "blast_primers",
    "check_pair",
    "check_primer",
    "cross_dimer",
    "end_stability",
    "find_binding_sites",
    "genomic_amplicon_risk",
    "hairpin",
    "is_structure_entry",
    "load_mirna_seed_sites",
    "longest_palindrome",
    "main",
    "neb_tm",
    "nn_thermodynamics",
    "parse_blast_text",
    "primer3_tm",
    "self_dimer",
    "summarise_blast",
    "three_prime_run",
    "transcript_seed_sites",
    "vector_homology",
]
