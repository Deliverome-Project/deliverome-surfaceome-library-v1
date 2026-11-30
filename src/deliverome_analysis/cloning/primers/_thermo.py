"""NEB-equivalent Tm and primer3 secondary-structure thermodynamics."""

from __future__ import annotations

import itertools
import math
import re
from dataclasses import dataclass
from typing import Any

from deliverome_analysis.cloning.seqtools import gc_content, reverse_complement


def _primer3() -> Any:
    """Import ``primer3`` lazily so public exports without GPL ``primer3-py`` remain importable."""
    try:
        import primer3
    except ImportError as exc:
        raise ImportError(
            "primer3-py is not installed. Install optional primer3-py (GPL-2.0-or-later) "
            "to run primer thermodynamics (hairpin/dimer/primer3_tm)."
        ) from exc
    return primer3


# --------------------------------------------------------------------------- #
# NEB parameters, read off https://tmcalculator.neb.com/data/tmcalculatordata.json
# --------------------------------------------------------------------------- #

#: Monovalent salt equivalent (mM) per NEB buffer.
NEB_BUFFER_SALT_MM: dict[str, int] = {
    "standard_taq": 55,
    "thermopol": 40,
    "hemo_klentaq": 70,
    "crimson_taq": 55,
    "longamp": 100,
    "longamphs": 100,
    "multiplex": 90,
    "phusion_hf": 222,
    "phusion_gc": 222,
    "phusionflex_hf": 222,
    "phusionflex_gc": 222,
    "onetaq_gc": 80,
    "onetaq_std": 54,
    "q5": 150,
    "q5mm": 150,
    "q5u": 170,
    "q5bd": 150,
}

#: Product group -> (buffer key, recommended primer concentration in nM).
NEB_PRODUCTS: dict[str, tuple[str, int]] = {
    "Q5": ("q5", 500),
    "Q5 Hot Start": ("q5", 500),
    "Q5 Master Mix": ("q5mm", 500),
    "Q5 Blood Direct": ("q5bd", 500),
}

#: Product groups NEB supports that this module does not, and why.
#:
#: NEB does not use one formula for everything. Its calculator selects a method
#: per product group, and Phusion additionally quarters the primer
#: concentration::
#:
#:     case "Phusion": case "Phusion Hot Start Flex": s = 5; v /= 4;
#:     default: s = 4;
#:
#: This module implements method 4 -- SantaLucia 1998 nearest-neighbour with the
#: Owczarzy 2008 salt correction -- which is what the Q5 family uses. Applying it
#: to Phusion reads about 8 degC high: measured against NEB, not assumed. Rather
#: than ship numbers for products nobody has checked, these raise.
UNSUPPORTED_PRODUCTS: dict[str, str] = {
    "Phusion": "NEB uses method 5 and Ct/4; method 4 reads ~8 degC high",
    "Phusion GC": "as Phusion: method 5 and Ct/4",
    "Phusion Hot Start Flex": "as Phusion: method 5 and Ct/4",
    "Q5U Hot Start": "buffer q5u is 170 mM, not validated against NEB",
    "OneTaq": "method 4 but unvalidated; buffer onetaq_std 54 mM, Ct 200 nM",
    "OneTaq Hot Start": "unvalidated",
    "Taq": "unvalidated; buffer standard_taq 55 mM, Ct 200 nM",
    "Hot Start Taq": "unvalidated",
    "LongAmp Taq": "unvalidated; buffer longamp 100 mM, Ct 400 nM",
    "Master Mix": "method depends on whether the mix is Phusion-based",
    "Vent": "unvalidated",
    "Deep Vent": "unvalidated",
    "Hemo KlenTaq": "unvalidated",
    "EpiMark Hot Start": "unvalidated",
}

#: NEB refuses to recommend an annealing temperature above this for Q5/Phusion.
NEB_ANNEAL_CEILING_C = 72.0

# SantaLucia (1998) unified nearest-neighbour parameters.
# dH kcal/mol, dS cal/mol/K.
NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2),
    "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),
    "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),
    "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),
    "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),
    "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
    "CC": (-8.0, -19.9),
}

INIT_DH, INIT_DS = 0.2, -5.7  # duplex initiation
TERM_AT_DH, TERM_AT_DS = 2.2, 6.9  # penalty per terminal A/T
SYMMETRY_DS = -1.4  # self-complementary duplexes only
R_CAL = 1.987  # gas constant, cal/mol/K (NEB uses 1.987)

_VALID = re.compile(r"^[ACGT]+$")


def _clean(seq: str) -> str:
    s = re.sub(r"\s", "", seq).upper().replace("U", "T")
    if not s:
        raise ValueError("empty sequence")
    if not _VALID.match(s):
        bad = sorted(set(s) - set("ACGT"))
        raise ValueError(f"sequence has non-ACGT characters: {''.join(bad)}")
    return s


def nn_thermodynamics(seq: str) -> tuple[float, float]:
    """Unified NN dH (kcal/mol) and dS (cal/mol/K) for a perfect duplex."""
    s = _clean(seq)
    dh, ds = INIT_DH, INIT_DS
    for a, b in itertools.pairwise(s):
        step_dh, step_ds = NN[a + b]
        dh += step_dh
        ds += step_ds
    for end in (s[0], s[-1]):
        if end in "AT":
            dh += TERM_AT_DH
            ds += TERM_AT_DS
    if s == reverse_complement(s):
        ds += SYMMETRY_DS
    return dh, ds


def _owczarzy_monovalent(fgc: float, salt_m: float) -> float:
    """Owczarzy (2008) reciprocal salt correction, monovalent-only branch."""
    ln_salt = math.log(salt_m)
    return 1e-5 * (4.29 * fgc - 3.95) * ln_salt + 9.4e-6 * ln_salt * ln_salt


def neb_tm(seq: str, product: str = "Q5", ct_nm: float | None = None) -> float:
    """Melting temperature in degC, matching NEB's Tm calculator.

    ``product`` selects the buffer salt and the recommended primer
    concentration; ``ct_nm`` overrides the latter.
    """
    s = _clean(seq)
    if product not in NEB_PRODUCTS:
        if product in UNSUPPORTED_PRODUCTS:
            raise NotImplementedError(
                f"{product!r} is not validated against NEB here: "
                f"{UNSUPPORTED_PRODUCTS[product]}. Validated products: "
                f"{', '.join(sorted(NEB_PRODUCTS))}."
            )
        raise KeyError(f"unknown product {product!r}; validated: {', '.join(sorted(NEB_PRODUCTS))}")
    buffer_key, default_ct = NEB_PRODUCTS[product]
    salt_m = NEB_BUFFER_SALT_MM[buffer_key] / 1000.0
    ct_m = (default_ct if ct_nm is None else ct_nm) * 1e-9

    dh, ds = nn_thermodynamics(s)
    # NEB uses the primer concentration directly (primerc = 1e-6 * ct), with no
    # Ct/4 divisor -- the textbook divisor assumes two strands at equal
    # concentration, whereas a PCR primer is in large excess over its template.
    # Using Ct/4 here puts every Tm about 2 degC low.
    tm_1m = (dh * 1000.0) / (ds + R_CAL * math.log(ct_m))
    inv = 1.0 / tm_1m + _owczarzy_monovalent(gc_content(s), salt_m)
    return 1.0 / inv - 273.15


def anneal_temp(fwd: str, rev: str, product: str = "Q5") -> tuple[float, bool]:
    """NEB's recommended annealing temperature, and whether it hit the ceiling.

    NEB uses Ta = Tm(lower) + 1 for Q5 and Phusion, clamped to 72 degC. A
    clamped value is a ceiling, not a match -- it leaves no room to raise
    stringency if the first reaction is dirty, which is worth knowing before
    ordering rather than after.
    """
    low = min(neb_tm(fwd, product), neb_tm(rev, product))
    ta = low + 1.0
    if ta > NEB_ANNEAL_CEILING_C:
        return NEB_ANNEAL_CEILING_C, True
    return ta, False


# --------------------------------------------------------------------------- #
# Secondary structure -- primer3 (ntthal) does all of it
# --------------------------------------------------------------------------- #

#: Reaction conditions handed to primer3. Matched to Q5 as closely as its model
#: allows: 150 mM monovalent (NEB's Q5 buffer equivalent), 0.2 mM dNTPs,
#: 500 nM primer. primer3's own defaults are 50 mM / 50 nM and will read several
#: kcal/mol different, so always pass these rather than relying on defaults.
PRIMER3_CONDITIONS: dict[str, float] = {
    "mv_conc": 150.0,
    "dv_conc": 0.0,
    "dntp_conc": 0.2,
    "dna_conc": 500.0,
}


@dataclass
class Structure:
    """A hairpin or dimer as primer3 reports it."""

    dg: float  # kcal/mol at 37 degC; 0.0 when no structure is found
    tm: float  # melting temperature of the structure itself, degC
    found: bool
    ascii: str = ""

    @property
    def concerning(self) -> bool:
        """IDT's convention: flag below about -6 kcal/mol."""
        return self.found and self.dg <= -6.0


def _structure(result: Any, want_ascii: bool = False) -> Structure:
    if not result.structure_found:
        return Structure(0.0, float("nan"), False, "")
    return Structure(
        dg=result.dg / 1000.0,
        tm=result.tm,
        found=True,
        ascii=(result.ascii_structure or "") if want_ascii else "",
    )


def hairpin(seq: str, **kwargs: Any) -> Structure:
    """Most stable hairpin, via primer3's thermodynamic alignment."""
    opts: dict[str, Any] = PRIMER3_CONDITIONS | kwargs
    return _structure(_primer3().calc_hairpin(_clean(seq), output_structure=True, **opts), True)


def self_dimer(seq: str, **kwargs: Any) -> Structure:
    """Most stable homodimer."""
    opts: dict[str, Any] = PRIMER3_CONDITIONS | kwargs
    return _structure(_primer3().calc_homodimer(_clean(seq), output_structure=True, **opts), True)


def cross_dimer(a: str, b: str, **kwargs: Any) -> Structure:
    """Most stable heterodimer between two primers."""
    opts: dict[str, Any] = PRIMER3_CONDITIONS | kwargs
    return _structure(
        _primer3().calc_heterodimer(_clean(a), _clean(b), output_structure=True, **opts), True
    )


def end_stability(a: str, b: str, **kwargs: Any) -> Structure:
    """Stability of ``a``'s 3' end against ``b``.

    This is the configuration that matters: a duplex involving the 3' terminus
    can be extended into primer-dimer product, where an equally stable internal
    duplex only sequesters primer.
    """
    opts: dict[str, Any] = PRIMER3_CONDITIONS | kwargs
    return _structure(_primer3().calc_end_stability(_clean(a), _clean(b), **opts))


def primer3_tm(seq: str, **kwargs: Any) -> float:
    """primer3's own Tm, as an independent cross-check on :func:`neb_tm`.

    It will not equal ``neb_tm``: primer3 applies a different salt correction
    and does not implement NEB's product-specific conventions. Use ``neb_tm``
    for anything that has to agree with the calculator the lab quotes, and this
    to notice if the two ever diverge badly.
    """
    opts: dict[str, Any] = {k: v for k, v in (PRIMER3_CONDITIONS | kwargs).items()}
    tm: float = _primer3().calc_tm(_clean(seq), **opts)  # primer3 is untyped for mypy
    return tm


def longest_palindrome(seq: str) -> tuple[int, str, int]:
    """Longest reverse-complement palindrome, as (length, sequence, 1-based pos).

    A palindrome inside a primer makes it anneal to a copy of itself. Primers
    placed on polylinkers inherit one from the restriction site they sit on,
    which is the usual cause of a severe self-dimer.
    """
    s = _clean(seq)
    best = (0, "", 0)
    for i in range(len(s)):
        for j in range(i + 2, len(s) + 1, 2):
            sub = s[i:j]
            if sub == reverse_complement(sub) and len(sub) > best[0]:
                best = (len(sub), sub, i + 1)
    return best
