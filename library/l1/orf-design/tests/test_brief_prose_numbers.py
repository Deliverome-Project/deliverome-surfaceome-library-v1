# ruff: noqa: RUF001
"""The numbers the reviewer brief states in prose equal the ones measured from the tables.

``reviewer-package/brief_numbers.py`` measures every count into ``brief_numbers.json``; the
brief's prose is written by hand. Each claim below is a fragment of the brief with ``{}``
where a measured number goes, and the path to that number in ``brief_numbers.json``. The test
fails when the brief no longer contains the fragment with the measured value, so a table
change that moves a number cannot leave the prose behind. Offline: it reads only committed
files.

Requested by the coordinator after the 2026-11-14 independent audit ("add a test that checks
prose numbers against tables"); implemented by the Claude Code session l1-reviewer-package.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from pathlib import Path

import pytest

RP = Path(__file__).resolve().parents[1] / "reviewer-package"
BRIEF = (RP / "BRIEF.md").read_text()
NUMBERS = json.loads((RP / "brief_numbers.json").read_text())


def _ordered_extra_ug(slope: str) -> Callable[[dict], str]:
    def _calc(n: dict) -> str:
        delivered = n["order_plan"]["weighting"][slope]["extra_ug_assumed_total"]
        yield_frac = n["order_plan"]["assumed_ug"] / n["order_plan"]["ordered_ug"]
        return f"{delivered / yield_frac:.1f}"

    return _calc


#: (fragment with {} placeholders, paths/callables into brief_numbers.json, one per placeholder)
CLAIMS = [
    # section 7 placements
    (
        "| **1. N after SP** | Extracellular N-terminus with a cleavable signal peptide (includes 184 of {} GPI CDSs; the other 6 route to internal loops) | Between SP cleavage and fold onset ([metapredict](https://pubmed.ncbi.nlm.nih.gov/34480923/), [NetSurfP-3.0](https://pubmed.ncbi.nlm.nih.gov/35648435/), [AlphaFold pLDDT](https://pubmed.ncbi.nlm.nih.gov/34293799/)), re-verified by SignalP 6 with tag in place: native SP ({}) or Igκ swap ({}) | **{}** |",
        [
            "gpi.l1_gpi_members",
            "rungs.n_after_sp.arm.native_site",
            "rungs.n_after_sp.arm.igk_swap",
            "rungs.n_after_sp.built",
        ],
    ),
    (
        "| **4. C-terminal** | Extracellular C-terminus, cytoplasmic N-terminus | Tag at native C-terminus ({}), or relocated ({} total): moved to a passing stalk site after failing C-terminal structure refold ([`HPN`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0864), [`KLRF1`](https://surfaceome.deliverome.org/v1-review/?m=l1-p1070); {}) or upstream of a constitutive C-terminal furin cleavage site ([`ITM2B`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0976), [`COL23A1`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0464) [ref/[mouse](https://surfaceome.deliverome.org/v1-review/?m=l1-p3074)], [`COL25A1`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0465) [ref/[cyno](https://surfaceome.deliverome.org/v1-review/?m=l1-p2983)], [`EDA`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0539) [ref/[iso](https://surfaceome.deliverome.org/v1-review/?m=l1-p2435)/[cyno](https://surfaceome.deliverome.org/v1-review/?m=l1-p2986)], [`TNFSF12`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2245) [ref/[iso](https://surfaceome.deliverome.org/v1-review/?m=l1-p3294)]; {}) | **{}** |",
        [
            "rungs.cterm.built_arms_by_placement.C-terminal",
            lambda n: (
                n["rungs"]["cterm"]["built_arms_by_placement"]["internal, stalk (refold)"]
                + n["rungs"]["cterm"]["built_arms_by_placement"]["internal, before furin site"]
            ),
            "rungs.cterm.built_arms_by_placement.internal, stalk (refold)",
            "rungs.cterm.built_arms_by_placement.internal, before furin site",
            "rungs.cterm.members",
        ],
    ),
    (
        "| **5. Internal loops (+ snorkels)** | Neither terminus freely extracellular (both ends cytoplasmic, C-GPI [`BST2`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0188), or terminal fallback) | 1–3 ranked extracellular loop sites ({} loop constructs) + C-terminal snorkel companions ({}; capped at ≤ 3 constructs/protein) | **{}** |",
        [
            lambda n: sum(n["refold"]["by_group"]["internal"].values()),
            "rungs.snorkel.built_arms",
            "tag_paths.placement.internal",
        ],
    ),
    (
        # Reworded 2026-11-22: the brief now counts the decisions, not the built ones; built is
        # pinned by the tag-path table claim below (rungs.n_after_sp.built).
        "Of the {} CDSs decided here, {} keep their own signal\npeptide, {} have it replaced by "
        "the Igκ leader, {} get no N-terminal construct, and {} route to internal sites",
        [
            "rungs.n_after_sp.decisions",
            "rungs.n_after_sp.arm.native_site",
            "rungs.n_after_sp.arm.igk_swap",
            lambda n: n["rungs"]["n_after_sp"]["arm"].get("no_nterm_arm", 0),
            "rungs.n_after_sp.arm.routed_internal",
        ],
    ),
    ("| N after SP | {} | {} |", ["tag_paths.placement.N after SP", "rungs.n_after_sp.built"]),
    ("and never otherwise, and {} CDSs carry it:", ["rungs.igk.members_with_igk_leader"]),
    (
        "Among {} human references with a native SignalP 6 call, **{}** lose cleavage at *every* candidate",
        [
            "rungs.igk.rule_comparison.repredicted_members",
            "rungs.igk.native_confidence.no_candidate_preserved",
        ],
    ),
    (
        "candidate — **{}** despite native `p ≥ 0.9`",
        ["rungs.igk.native_confidence.no_candidate_preserved_native_ge_0_9"],
    ),
    (
        "preserves cleavage for **{} / 1,064** CDSs, versus {} at `cleavage + 1` and {} at the most disordered site within 20 aa",
        [
            "rungs.igk.rule_comparison.preserved_reprediction_gated",
            "rungs.igk.rule_comparison.preserved_cleavage_plus_1",
            "rungs.igk.rule_comparison.preserved_disorder_anchored",
        ],
    ),
    # internal and snorkel
    (
        "The order carries {} snorkel constructs, {} of which\npass",
        [
            "rungs.snorkel.built_arms",
            "refold.by_group.cterm: snorkel (TM module, then cassette).pass",
        ],
    ),
    # section 8 and the order
    ("| **All with a tag path** | **{}** | **{}** |", ["tag_paths.members", "order_plan.members"]),
    ("**{} constructs: {} pass, {} fail, ", ["refold.inserts", "refold.pass", "refold.fail"]),
    ("translates each of the {} constructs", ["refold.inserts"]),
    (
        "All {} folded constructs match residue for residue, {} of them as the mature chain",
        ["refold.fold_check_ok", "refold.ordered_igk_leader_inserts"],
    ),
    (
        "across **{}** built CDSs fill **{}** plates",
        ["order_plan.members", "order_plan.plates_per_set"],
    ),
    # swap risk
    (
        "All **{}** CDSs exceeding our 100-nt shared-tract gate",
        ["swap_risk.schemes.linkers_only.members_over_gate_100"],
    ),
    # structure models and GPI
    (
        "| identical | {} | the model is of exactly this protein |",
        ["structure_match.verdict_active.identical"],
    ),
    (
        "| different | {} | the model is another form",
        ["structure_match.verdict_active.different"],
    ),
    ("| NetGPI calls a form anchored | {} | yes |", ["gpi.basis.netgpi_anchored"]),
    ("That gives {} GPI genes with {} L1 CDSs.", ["gpi.gpi_set_genes", "gpi.l1_gpi_members"]),
    # swap impurity by construct length (section 3)
    (
        "median specific-partner swap rate: {}% in the longest quarter vs. {}% in the shortest; Spearman `r = {}`): only "
        "the {} barcodes > 1%",
        [
            "swap_pool.by_length.longest_quarter_specific_median_pct",
            "swap_pool.by_length.shortest_quarter_specific_median_pct",
            "swap_pool.by_length.spearman_length_vs_specific",
            "swap_pool.by_length.barcodes_over_1pct",
        ],
    ),
    ("(max {}%,", ["swap_pool.by_length.max_specific_pct"]),
    # proteoform audit and canonical proteins with no Ensembl transcript (section 5)
    (
        "(including {} genes where no Ensembl 115 transcript encodes the UniProt canonical\n  protein — {} same-length allele differences and {} length differences;",
        [
            "reference.canonical_without_transcript.genes",
            "reference.canonical_without_transcript.same_length_residues_differ",
            "reference.canonical_without_transcript.length_differs",
        ],
    ),
    (
        "{} of the\n  188 non-canonical picks tripped a structural/SP/TM/Pfam check and {} carried an unflagged > 10%",
        [
            "proteoform_audit.flagged_major",
            "proteoform_audit.unflagged_over_10pct",
        ],
    ),
    # The brief's PeptideAtlas evidence is now the 2026-11-22 review's full-accession query,
    # not the audit's pinned-pool query (which covered only some genes).
    (
        "querying PeptideAtlas build 607 across all {} reviewed UniProt accessions of {} differing genes\n"
        "  ({} peptides only for our form, {} only for canonical, {} both, {} neither)",
        [
            "proteoform_review.accessions_queried",
            "proteoform_review.reviewed",
            "proteoform_review.evidence_class.ours_supported",
            "proteoform_review.evidence_class.canonical_supported",
            "proteoform_review.evidence_class.both",
            "proteoform_review.evidence_class.neither",
        ],
    ),
    # isoform panel as drawn (section 5); refilled by the redraw
    (
        "| Isoforms | {} ({} genes) | 100 observed + 50 prediction-only | type I {}, multipass "
        "N-terminus cytoplasmic {}, multipass N-terminus extracellular {}, type II {}, GPI {}, "
        "type III {} |",
        [
            "isoform_panel.size",
            "isoform_panel.genes",
            "isoform_panel.by_class.type I",
            "isoform_panel.by_class.multipass N-in",
            "isoform_panel.by_class.multipass N-out",
            "isoform_panel.by_class.type II",
            "isoform_panel.by_class.GPI",
            "isoform_panel.by_class.type III",
        ],
    ),
    (
        "({} picks from an initial pre-gate draw were replaced",
        ["isoform_panel.replaced"],
    ),
    # The class table since the 2026-11-22 redraw: multipass is two strata, the cohort and gate
    # are the rebuilt ones, and the panel column splits observed + prediction-only.
    *[
        (
            f"| {label} | {{}} | {{}} | {{}} | {{}} ({{}} + {{}}) | {{}} | {{}} |",
            [
                f"isoform_panel.classes.{c}.{k}"
                for k in (
                    "library_genes",
                    "cohort_forms",
                    "drawable_forms_gate_of_record",
                    "panel_forms",
                    "panel_forms_observed",
                    "panel_forms_prediction_only",
                    "uniform_expected_from_drawable",
                    "enrichment_vs_uniform_drawable",
                )
            ],
        )
        for label, c in (
            ("type I", "type I"),
            ("multipass, N-terminus extracellular", "multipass N-out"),
            ("multipass, N-terminus cytoplasmic", "multipass N-in"),
            ("type II", "type II"),
            ("GPI", "GPI"),
            ("type III", "type III"),
        )
    ],
    # native vs Igκ signal peptides (section 6)
    (
        "Of the CDSs tagged after a signal peptide, {} keep their own and\n{} have it replaced "
        "by the Igκ leader; at residue 1, {} multipass and {} type III CDSs",
        [
            "rungs.igk.n_after_sp.native_site",
            "rungs.igk.n_after_sp.igk_swap",
            "rungs.igk.multipass.igk_tag",
            "rungs.igk.type3.igk_tag",
        ],
    ),
    # section 3 swap risk
    (
        "to **{}%** (2.50% exact;",
        ["swap_pool.total_pct"],
    ),
    (
        "| the tag (wrong-protein fusions) | every pair | 4.61% | 3.14% | **{}%** |",
        [lambda n: f"{n['swap_pool']['shared_tag_chimera_pct']:.2f}"],
    ),
    (
        "{}% library-wide ({}% chimeras, {}% mislabels) and {}% median per barcode",
        [
            "swap_pool.specific_pct",
            "swap_pool.specific_chimera_pct",
            "swap_pool.specific_mislabel_pct",
            "swap_pool.specific_median_per_barcode_pct",
        ],
    ),
    # section 9 cassette uniqueness and snorkel count
    (
        "all **{} tag sequences are unique**",
        ["order_plan.inserts"],
    ),
    (
        "Each of the {} snorkel constructs",
        ["rungs.snorkel.built_arms"],
    ),
    # section 10 order plan & pooling
    (
        "(at 3.5×/kb: **{} µg** per pool at 100 ng/µL, **{} µg** at 75 ng/µL, **{} µg** at 50 ng/µL)",
        [
            ("order_plan", "concentration_scenarios", "100_ng_ul", "pool_ug_total_per_pool_x3.5"),
            ("order_plan", "concentration_scenarios", "75_ng_ul", "pool_ug_total_per_pool_x3.5"),
            ("order_plan", "concentration_scenarios", "50_ng_ul", "pool_ug_total_per_pool_x3.5"),
        ],
    ),
    (
        "only the **{}** constructs over 4.3 kb exceed a single 5-µL pooling well",
        ["order_plan.inserts_over_threshold"],
    ),
    (
        "| 2.0× | 13× / 17× | 31× / 48× | {} µg / {} µg |",
        [
            ("order_plan", "weighting", "x2.0", "extra_ug_assumed_total"),
            _ordered_extra_ug("x2.0"),
        ],
    ),
    (
        "| 2.5× | 29× / 40× | 94× / 145× | {} µg / {} µg |",
        [
            ("order_plan", "weighting", "x2.5", "extra_ug_assumed_total"),
            _ordered_extra_ug("x2.5"),
        ],
    ),
    (
        "| 3.5× | 100× / 136× | 495× / 769× | {} µg / {} µg |",
        [
            ("order_plan", "weighting", "x3.5", "extra_ug_assumed_total"),
            _ordered_extra_ug("x3.5"),
        ],
    ),
    # section 11 reproducibility order count
    (
        "holds all **{}** constructs across **{}** built CDSs",
        ["order_plan.inserts", "order_plan.members"],
    ),
    # section 1 & appendix regression guards (added after 2026-12-10 pre-launch audit)
    (
        "; {} inserts exceed 4,300 nt)",
        ["order_plan.inserts_over_threshold"],
    ),
    (
        "**{}** keep their native SP ({} before fold, {} inside predicted fold, and {} across shifted-cleavage",
        [
            "rungs.n_after_sp.arm.native_site",
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: re-prediction-gated site before the predicted fold (rule 1, Becca 2026-11-11)"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: only preserved sites lie inside the predicted fold (rule 2)"
            ],
            lambda n: (
                n["rungs"]["n_after_sp"]["arm"]["native_site"]
                - n["rungs"]["n_after_sp"]["by_rule"][
                    "native: re-prediction-gated site before the predicted fold (rule 1, Becca 2026-11-11)"
                ]
                - n["rungs"]["n_after_sp"]["by_rule"][
                    "native: only preserved sites lie inside the predicted fold (rule 2)"
                ]
            ),
        ],
    ),
    (
        "and **{}** swap to Igκ ({} post-tag cleavage loss/supplemental/refold, {} weak SignalP 6, {} DeepTMHMM v1-only SP, {} short-N-tail multipass ≤ 50 aa",
        [
            "rungs.n_after_sp.arm.igk_swap",
            lambda n: (
                n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: native signal peptide fails at every site (rule 4)"
                ]
                + n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: round-2 SignalP, Igκ form keeps the leader's cleavage"
                ]
                + n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: next SignalP-passing form after a failed refold"
                ]
            ),
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "igk: weak predicted signal peptide (cleavage-site probability < 0.5; Becca 2026-11-14)"
            ],
            lambda n: (
                n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: only DeepTMHMM v1 calls the signal peptide; a second source confirms it"
                ]
                + n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: only DeepTMHMM v1 calls it; a second source places the cleavage elsewhere"
                ]
            ),
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "igk: short-N-tail multipass (n_tm >= 2, mature N-tail <= 50 aa; Becca 2026-11-30)"
            ],
        ],
    ),
    (
        "and {} dossier-review / 3D disulfide / post-tag SignalP 6 / N-glyc swaps).",
        [
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "igk: r3 dossier review Igκ swap (Becca 2026-12-06)"
            ],
        ],
    ),
    (
        "cleavage preserved before the fold ({}), at the most disordered\n"
        "  cleavage-keeping site inside the predicted fold ({}), slightly shifted but still upstream of\n"
        "  the tag ({}), verified in ortholog/supplemental SignalP 6 runs ({}: {} ortholog + {}\n"
        "  supplemental), placed past an annotated UniProt N-terminal propeptide ({}), moved to the next\n"
        "  SignalP-passing site after an initial refold flag ({}), dossier-review, 3D disulfide-clearance &\n"
        "  N-glyc sequon relocations ({}:",
        [
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: re-prediction-gated site before the predicted fold (rule 1, Becca 2026-11-11)"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: only preserved sites lie inside the predicted fold (rule 2)"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: cleavage shifts but stays upstream of the cassette (rule 3)"
            ],
            lambda n: (
                n["rungs"]["n_after_sp"]["by_rule"][
                    "native: ortholog SignalP release admitted (rule 5)"
                ]
                + n["rungs"]["n_after_sp"]["by_rule"][
                    "native: round-2 SignalP on members with no prior call"
                ]
            ),
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: ortholog SignalP release admitted (rule 5)"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: round-2 SignalP on members with no prior call"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: moved past a UniProt N-terminal pro-peptide"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: next SignalP-passing site after a failed refold"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "native: r3 dossier review relocation or isoform swap (Becca 2026-12-06)"
            ],
        ],
    ),
    (
        "Native cleavage lost at every tagged candidate site* ({}: {} rule 4 + {} supplemental + {}",
        [
            lambda n: (
                n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: native signal peptide fails at every site (rule 4)"
                ]
                + n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: round-2 SignalP, Igκ form keeps the leader's cleavage"
                ]
                + n["rungs"]["n_after_sp"]["by_rule"][
                    "igk: next SignalP-passing form after a failed refold"
                ]
            ),
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "igk: native signal peptide fails at every site (rule 4)"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "igk: round-2 SignalP, Igκ form keeps the leader's cleavage"
            ],
            lambda n: n["rungs"]["n_after_sp"]["by_rule"][
                "igk: next SignalP-passing form after a failed refold"
            ],
        ],
    ),
]


def get(path: str | tuple[str, ...] | Callable[[dict], object]):
    if callable(path):
        return path(NUMBERS)
    parts = path.split(".") if isinstance(path, str) else path
    node = NUMBERS
    for part in parts:
        node = node[part]
    return node


def fmt(v, path="") -> str:
    if isinstance(path, str) and path.endswith("uniform_expected_from_drawable"):
        return f"{float(v):.1f}"
    if isinstance(v, float) and v.is_integer():
        v = int(v)
    return f"{v:,}" if isinstance(v, int) else str(v)


@pytest.mark.parametrize(("fragment", "paths"), CLAIMS, ids=[c[0][:40] for c in CLAIMS])
def test_brief_states_the_measured_number(fragment, paths):
    expected = fragment.format(*(fmt(get(p), p) for p in paths))
    assert expected in BRIEF, f"brief should say: {expected!r}"


def test_brief_active_overrides_and_ladder_lengths():
    import csv
    import gzip

    with gzip.open(RP / "l1_order_catalog.tsv.gz", "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    active_members = {r["design_id"] for r in rows}

    with (RP.parent / "lane_overrides.tsv").open() as fh:
        ov = list(csv.DictReader(fh, delimiter="\t"))
    active_ov = sum(1 for r in ov if r["design_id"] in active_members)
    assert f"(**{active_ov}** active overrides total;" in BRIEF

    by_member = {r["design_id"]: int(r["vector_bp"]) for r in rows}
    for gene, mid in (("FOLR1", "l1-p0654"), ("TFRC", "l1-p2131"), ("PTPRC", "l1-p1709")):
        bp = by_member[mid]
        assert f"/ {bp:,} bp" in BRIEF, f"{gene} ({mid}) vector_bp {bp:,} missing from BRIEF.md"
