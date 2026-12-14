"""Deterministic S3E8 surface-proteomics rescue rules (2026-12-12) for S1E3 ``final_library.py``.

Two zero-hardcoding, deterministic rules evaluated on live ``2026-12-12-abundance-v16``
(118 admitted intact-cell surface-labeling arms across 92 publications vs 77 membrane-fractionation
controls), completely independent of ``oe_calls_136.tsv``:

* **Rule 1 (surface-fraction rescue):** Any cohort gene failing *only* Gate 3 (``surface fraction``)
  while passing all other deterministic S1E3 gates, with:
  - ``>= 5`` admitted S3E8 publications (``2026-12-12-abundance-v16``),
  - ``evidence_grade_summary in {"direct_multi_method", "direct_single_method"}``,
  - ``primary_compartment not in {"ER", "mitochondrion", "nucleus", "cytosol", "secreted"}``, and
  - ``not (primary_compartment in {"Golgi", "lysosome"} and llm_family in {"enzyme", "transporter"})``.

* **Rule 2 (proteomics-gap anchored rescue):** Any cohort gene failing *only* Gate 4 (``anchored``)
  while passing all other deterministic S1E3 gates, meeting S3E8 Rule B proteomics-gap criteria
  (``>= 20`` admitted S3E8 surface publications and Laplace-smoothed log-odds ratio
  ``lod_membrane > 0.5`` vs membrane-fractionation controls), and carrying a reviewed UniProtKB
  ``TRANSMEM`` or ``GPI-anchor`` feature annotation.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

S3E8_RULE1_MIN_PUBS = 5
S3E8_RULE1_EVIDENCE_GRADES = frozenset({"direct_multi_method", "direct_single_method"})
S3E8_RULE1_EXCLUDED_COMPARTMENTS = frozenset(
    {"ER", "mitochondrion", "nucleus", "cytosol", "secreted"}
)
S3E8_RULE1_INTRACELLULAR_NO_ENZYME_TRANSPORTER = frozenset({"Golgi", "lysosome"})
S3E8_RULE1_EXCLUDED_INTRACELLULAR_FAMILIES = frozenset({"enzyme", "transporter"})

S3E8_RULE2_MIN_PUBS = 20
S3E8_RULE2_MIN_LOD_MEMBRANE = 0.5


def passes_s3e8_rule1(
    record: Mapping[str, Any],
    s3e8_row: Mapping[str, Any] | None,
    *,
    failing_gate: str | None,
    passes_other_gates: bool,
) -> bool:
    """Return True if ``record`` qualifies under Rule 1 (surface-fraction rescue)."""
    if failing_gate != "surface fraction" or not passes_other_gates or not s3e8_row:
        return False
    if int(s3e8_row.get("s3e8_admitted_pubs") or 0) < S3E8_RULE1_MIN_PUBS:
        return False
    filters = record.get("filters") or {}
    if filters.get("evidence_grade_summary") not in S3E8_RULE1_EVIDENCE_GRADES:
        return False
    primary_compartment = record.get("primary_compartment") or ""
    if primary_compartment in S3E8_RULE1_EXCLUDED_COMPARTMENTS:
        return False
    if (
        primary_compartment in S3E8_RULE1_INTRACELLULAR_NO_ENZYME_TRANSPORTER
        and filters.get("llm_family") in S3E8_RULE1_EXCLUDED_INTRACELLULAR_FAMILIES
    ):
        return False
    return True


def passes_s3e8_rule2(
    s3e8_row: Mapping[str, Any] | None,
    *,
    failing_gate: str | None,
    passes_other_gates: bool,
) -> bool:
    """Return True if a gene qualifies under Rule 2 (Rule B anchored + UniProt FT anchor)."""
    if failing_gate != "anchored" or not passes_other_gates or not s3e8_row:
        return False
    if int(s3e8_row.get("s3e8_admitted_pubs") or 0) < S3E8_RULE2_MIN_PUBS:
        return False
    lod_raw = s3e8_row.get("s3e8_lod_membrane")
    if lod_raw in (None, ""):
        return False
    if float(lod_raw) <= S3E8_RULE2_MIN_LOD_MEMBRANE:
        return False
    has_tm = str(s3e8_row.get("uniprot_ft_transmem", "")).lower() == "true"
    has_gpi = str(s3e8_row.get("uniprot_ft_gpi", "")).lower() == "true"
    return has_tm or has_gpi
