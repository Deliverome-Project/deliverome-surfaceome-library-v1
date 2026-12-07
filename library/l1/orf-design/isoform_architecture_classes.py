"""Membrane-architecture classes in the library, the isoform cohort and the isoform panel,
and how far the class-stratified draw departs from a uniform one.

Becca, 2026-11-20, on "(type I, type II, type III, GPI, multipass)": "isn't TIII also
multipass? what's the initial distribution of these classes and any other classes to
consider? what is the enrichment vs baseline of uniform?"

**The classes are the isoform sampler's** (``sample_isoform_panel.classify``), assigned per
GENE from the gene's selected reference, never from the isoform's own sequence:

| Class | Rule, in order |
|---|---|
| GPI | the gene is in the GPI set (``gpi_set.tsv``), whatever its helix count |
| multipass N-out | 2 or more TM helices, N-terminus extracellular |
| multipass N-in | 2 or more TM helices, N-terminus cytoplasmic |
| type I | 1 TM helix, a signal peptide, N-terminus extracellular |
| type II | 1 TM helix, no signal peptide, N-terminus cytoplasmic |
| type III | 1 TM helix, no signal peptide, N-terminus extracellular |
| single-pass other | 1 TM helix in any other combination (a signal peptide with a cytoplasmic N-terminus) |
| no TM helix | no TM helix and not GPI; excluded from the panel |

Type III here is UniProt's "single-pass type III" (a signal-anchor protein that puts its
N-terminus outside), so it is single-pass by definition; some textbooks use "type III" for
multipass proteins instead, which is not this usage. The topology is the one the sampler read
when the panel was drawn: DeepTMHMM v1 from the April accessible-surfaceome tables, looked up
by the reference's UniProt accession, or the v1 run on references those tables lacked
(``library_reference_missing_topology.3line``), all from the pinned panel inputs.

Beside it, for the classes worth considering, each gene's BUILT reference protein (the active
L1 ``library_reference`` member) is classified the same way on its own DeepTMHMM v1 string,
matched by sequence, and split further:

* multipass by N-terminal side (outside, e.g. GPCRs, or inside), which decides whether a
  residue-1 tag can be extracellular;
* type II with a C-terminal tail of at most 30 residues after the helix (tail-anchored-like;
  a tail anchor inserts post-translationally, so its tag behaviour can differ from a type II
  signal anchor).

**Since 2026-11-22** (Becca: "yes let's split this up into two"; "yes we should always rebuild
with the latest") the panel is the applied redraw, so the counts follow it: multipass is the two
strata the redraw draws (``redraw_isoform_panel_2026_11_22.split_classify``), the cohort is the
rebuilt cohort (``isoform_cohort_rebuild.tsv``), the gate is the gate that redraw read
(``isoform_gate_rebuild.tsv``, every form judged on its own DeepTMHMM v1 prediction) and the
panel is ``isoform_panel.tsv`` as written by ``write_panels_of_record.py`` (the redraw plus the
six refills). The earlier cohort-of-record and full-v1 gate columns are gone with the old
cohort. Updated by Claude Code session l1-review-export-scope (brief-reconciliation fork).

"Uniform" for the isoform panel is the draw the sampler would make without strata: 100 forms
uniformly from the observed tier and 50 from the prediction-only tier, so a class's expected
count is ``100 * p_observed + 50 * p_prediction_only``. Enrichment is the panel count over that
expectation, against both the cohort the allocation is computed from and the gate-passing
forms a uniform draw could actually use.

For the consolidated ortholog panel (``ortholog_panel_adopted.tsv``, n = 200 active orthologs:
100 mouse + 100 cyno, split 50/50 into near and diverged bands), each member is mapped to the
same six membrane classes by splitting ``multipass`` by human N-terminal orientation from the
sampleable 1:1 Compara 116 pool (``ortholog_architecture_gate.tsv``, n = 3,643 pairs). The
ortholog uniform expectation is the unstratified draw of 50 pairs per ``(species, band)`` cell:
``sum_{species, band} 50 * p(class | species, band)`` over the 3,643 sampleable pairs (with the
2,393-gene library share also recorded for reference).

    uv run --locked python isoform_architecture_classes.py
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
AP = REPO / "library/l1/proteoform-selection"
sys.path.insert(0, str(AP))
sys.path.insert(0, str(HERE))

OUT = HERE / "isoform_architecture_classes.tsv"
OUT_GENES = HERE / "isoform_architecture_classes_genes.tsv"
SUMMARY = HERE / "isoform_architecture_classes_summary.json"
FIGURE = HERE / "figures" / "isoform_architecture_classes"
CLASSES = [
    "type I",
    "type II",
    "type III",
    "GPI",
    "multipass N-out",
    "multipass N-in",
    "single-pass other",
    "no TM helix",
    "unclassified",
]
TAIL_ANCHOR_MAX = 30
N_OBSERVED, N_PREDICTED = 100, 50
N_ORTHO_PER_BAND = 50
ORTHO_BANDS = (("mouse", "near"), ("mouse", "diverged"), ("cyno", "near"), ("cyno", "diverged"))


def ortholog_class_6(row: dict) -> str:
    """Map an ortholog pool row onto the six-class membrane taxonomy."""
    tc = row["topology_class"]
    if tc == "multipass":
        ori = row["human_n_orientation"]
        if ori == "O":
            return "multipass N-out"
        if ori == "I":
            return "multipass N-in"
        return "unclassified"
    return tc


def read(path: Path) -> list[dict]:
    with Path(path).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def v1_features(topo: str) -> dict:
    runs, j = [], 0
    while j < len(topo):
        if topo[j] == "M":
            k = j
            while k < len(topo) and topo[k] == "M":
                k += 1
            runs.append((j, k))
            j = k
        else:
            j += 1
    non_signal = [c for c in topo if c != "S"]
    first = next((c for c in non_signal if c in "IO"), None)
    return {
        "tm": len(runs),
        "sp": topo.count("S"),
        "n_term": {"O": "extracellular", "I": "cytoplasmic"}.get(first, "indeterminate"),
        "c_tail": len(topo) - runs[-1][1] if runs else "",
    }


def built_reference_rows(genes, v1: dict, cls: dict, gpi, classify) -> list[dict]:
    """Per gene: the panel class beside the class of its built reference's own v1 string."""
    gene_rows = []
    for g in genes:
        f = v1_features(v1[g]) if g in v1 else None
        own = classify(f["tm"], f["sp"], f["n_term"], g in gpi) if f else "no built reference"
        sub = ""
        if f and own.startswith("multipass"):
            sub = f"multipass, N-terminus {f['n_term']}"
        elif f and own == "type II" and f["c_tail"] != "" and f["c_tail"] <= TAIL_ANCHOR_MAX:
            sub = f"type II, C-tail <= {TAIL_ANCHOR_MAX} aa (tail-anchored-like)"
        gene_rows.append(
            {
                "gene": g,
                "panel_class": cls[g],
                "built_reference_class_v1": own,
                "built_reference_subclass": sub,
                "tm_helices_v1": f["tm"] if f else "",
                "signal_peptide_length_v1": f["sp"] if f else "",
                "n_terminus_v1": f["n_term"] if f else "",
                "c_tail_after_last_tm": f["c_tail"] if f else "",
            }
        )
    return gene_rows


def write_tsv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _ortholog_counts() -> tuple[
    list[dict],
    list[dict],
    Counter,
    dict[tuple[str, str], Counter],
    Counter,
    dict[str, Counter],
    Counter,
]:
    """Load and validate the ortholog sampleable pool (3,643 pairs) and adopted panel (200 forms)."""
    ortho_gate = read(HERE / "ortholog_architecture_gate.tsv")
    ortho_gate_by_id = {r["form_id"]: r for r in ortho_gate}
    ortho_panel = read(HERE / "ortholog_panel_adopted.tsv")
    for r in ortho_panel:
        g_row = ortho_gate_by_id.get(r["form_id"])
        assert g_row is not None, f"adopted ortholog missing from gate table: {r['form_id']}"
        assert g_row["topology_class"] == r["topology_class"], (
            f"ortholog class drift for {r['form_id']}"
        )
        assert (g_row["species"], g_row["band"]) == (r["species"], r["band"]), (
            f"ortholog stratum drift for {r['form_id']}"
        )
    ortho_pool = Counter(ortholog_class_6(r) for r in ortho_gate)
    ortho_pool_sb = {
        sb: Counter(ortholog_class_6(r) for r in ortho_gate if (r["species"], r["band"]) == sb)
        for sb in ORTHO_BANDS
    }
    ortho_pan = Counter(ortholog_class_6(ortho_gate_by_id[r["form_id"]]) for r in ortho_panel)
    ortho_pan_species = {
        sp: Counter(
            ortholog_class_6(ortho_gate_by_id[r["form_id"]])
            for r in ortho_panel
            if r["species"] == sp
        )
        for sp in ("mouse", "cyno")
    }
    ortho_pan_genes = Counter(
        ortholog_class_6(ortho_gate_by_id[r["form_id"]])
        for r in {r["human_symbol"]: r for r in ortho_panel}.values()
    )
    return (
        ortho_gate,
        ortho_panel,
        ortho_pool,
        ortho_pool_sb,
        ortho_pan,
        ortho_pan_species,
        ortho_pan_genes,
    )


def _build_class_rows(
    *,
    n_genes: int,
    lib: Counter,
    coh: dict[str, Counter],
    drawable: dict[str, Counter],
    coh_genes: Counter,
    pan: Counter,
    pan_tier: dict[str, Counter],
    pan_genes: Counter,
    n_ortho_gate: int,
    n_ortho_panel: int,
    ortho_pool: Counter,
    ortho_pool_sb: dict[tuple[str, str], Counter],
    ortho_pan: Counter,
    ortho_pan_species: dict[str, Counter],
    ortho_pan_genes: Counter,
) -> list[dict]:
    """Assemble the per-architecture-class summary rows for isoform and ortholog panels."""

    def expected(pools: dict[str, Counter], c: str) -> float:
        # Uniform within each tier, over the classes the sampler can draw (it drops no-TM).
        out = 0.0
        for t, n in (("observed", N_OBSERVED), ("full_only", N_PREDICTED)):
            usable = sum(v for k, v in pools[t].items() if k not in ("no TM helix", "unclassified"))
            if c not in ("no TM helix", "unclassified") and usable:
                out += n * pools[t][c] / usable
        return out

    def expected_ortho(c: str) -> float:
        # Uniform within each (species, band) cell (50 per cell, 200 total) over the 3,643 pool.
        out = 0.0
        for sb in ORTHO_BANDS:
            usable = sum(
                v for k, v in ortho_pool_sb[sb].items() if k not in ("no TM helix", "unclassified")
            )
            if c not in ("no TM helix", "unclassified") and usable:
                out += N_ORTHO_PER_BAND * ortho_pool_sb[sb][c] / usable
        return out

    rows = []
    for c in CLASSES:
        e_coh, e_draw = expected(coh, c), expected(drawable, c)
        e_ortho_pool = expected_ortho(c)
        e_ortho_lib = n_ortho_panel * lib[c] / n_genes
        rows.append(
            {
                "class": c,
                "library_genes": lib[c],
                "library_share": round(lib[c] / n_genes, 4),
                "cohort_genes": coh_genes[c],
                "cohort_forms_observed": coh["observed"][c],
                "cohort_forms_prediction_only": coh["full_only"][c],
                "cohort_forms": coh["observed"][c] + coh["full_only"][c],
                "drawable_forms_gate_of_record": drawable["observed"][c] + drawable["full_only"][c],
                "panel_forms": pan[c],
                "panel_forms_observed": pan_tier["observed"][c],
                "panel_forms_prediction_only": pan_tier["prediction_only"][c],
                "panel_genes": pan_genes[c],
                "uniform_expected_from_cohort": round(e_coh, 1),
                "enrichment_vs_uniform_cohort": round(pan[c] / e_coh, 2) if e_coh else "",
                "uniform_expected_from_drawable": round(e_draw, 1),
                "enrichment_vs_uniform_drawable": round(pan[c] / e_draw, 2) if e_draw else "",
                "ortholog_pool_pairs": ortho_pool[c],
                "ortholog_pool_share": round(ortho_pool[c] / n_ortho_gate, 4),
                "ortholog_panel_forms": ortho_pan[c],
                "ortholog_panel_mouse": ortho_pan_species["mouse"][c],
                "ortholog_panel_cyno": ortho_pan_species["cyno"][c],
                "ortholog_panel_genes": ortho_pan_genes[c],
                "ortholog_uniform_expected_from_pool": round(e_ortho_pool, 1),
                "ortholog_enrichment_vs_uniform_pool": (
                    round(ortho_pan[c] / e_ortho_pool, 2) if e_ortho_pool else ""
                ),
                "ortholog_uniform_expected_from_library": round(e_ortho_lib, 1),
                "ortholog_enrichment_vs_uniform_library": (
                    round(ortho_pan[c] / e_ortho_lib, 2) if e_ortho_lib else ""
                ),
            }
        )
    return rows


def main() -> int:
    import rebuild_isoform_cohort as rb
    import sample_isoform_panel as s
    from gpi import gpi_genes
    from redraw_isoform_panel_2026_11_22 import split_classify

    from deliverome_analysis.cloning import library_design as ld
    from deliverome_analysis.surfaceome import topology

    gpi = gpi_genes(HERE / "gpi_set.tsv")
    genes = rb.library_genes()

    # Classify every active built L1 reference directly from its sequence-matched DeepTMHMM v1
    # string and gpi_set.tsv (zero unclassified, zero excluded genes).
    manifest = HERE / "candidate_manifest_tranches.tsv"
    refs = {
        m["gene_symbol"]: m["sequence"]
        for m in ld.designed_proteins(manifest, library=ld.LIBRARY_L1).values()
        if m["candidate_set"] == "library_reference"
    }
    rep = topology.resolve(refs, tool=topology.TOOL_V1)
    v1 = {r["key"]: r["per_residue_topology"] for r in rep.to_dict("records") if r["found"]}
    classify = split_classify(s.classify)
    cls = {
        g: (
            classify(f["tm"], f["sp"], f["n_term"], g in gpi)
            if (f := (v1_features(v1[g]) if g in v1 else None)) is not None
            else "unclassified"
        )
        for g in genes
    }
    gene_rows = built_reference_rows(genes, v1, cls, gpi, classify)

    cohort = read(rb.OUT_COHORT)
    gate_path = HERE / "isoform_gate_2026_11_23.tsv"
    if not gate_path.exists():
        gate_path = rb.OUT_GATE
    gate = {r["form_id"]: r["verdict"] for r in read(gate_path)}
    panel = read(HERE / "isoform_panel.tsv")
    fid = lambda r: f"{r['gene']}:{r['uniprot'].strip() or r['ensembl_transcripts']}"  # noqa: E731
    tiers = ("observed", "full_only")

    def counts(rows, key=lambda r: cls.get(r["gene"], "unclassified")) -> Counter:
        return Counter(key(r) for r in rows)

    lib = Counter(cls.values())
    coh = {t: counts([r for r in cohort if r["cohort_tier"] == t]) for t in tiers}
    drawable = {
        t: counts([r for r in cohort if r["cohort_tier"] == t and gate.get(fid(r)) == "pass"])
        for t in tiers
    }
    pan_tier = {
        t: Counter(r["topology_class"] for r in panel if r["panel_tier"] == t)
        for t in ("observed", "prediction_only")
    }
    pan = Counter(r["topology_class"] for r in panel)
    assert pan == counts(panel), "panel classes differ from the gene class map"
    coh_genes = Counter(cls[g] for g in {r["gene"] for r in cohort})
    pan_genes = Counter(cls[g] for g in {r["gene"] for r in panel})

    (
        ortho_gate,
        ortho_panel,
        ortho_pool,
        ortho_pool_sb,
        ortho_pan,
        ortho_pan_species,
        ortho_pan_genes,
    ) = _ortholog_counts()

    rows = _build_class_rows(
        n_genes=len(genes),
        lib=lib,
        coh=coh,
        drawable=drawable,
        coh_genes=coh_genes,
        pan=pan,
        pan_tier=pan_tier,
        pan_genes=pan_genes,
        n_ortho_gate=len(ortho_gate),
        n_ortho_panel=len(ortho_panel),
        ortho_pool=ortho_pool,
        ortho_pool_sb=ortho_pool_sb,
        ortho_pan=ortho_pan,
        ortho_pan_species=ortho_pan_species,
        ortho_pan_genes=ortho_pan_genes,
    )
    write_tsv(OUT, rows)
    write_tsv(OUT_GENES, gene_rows)

    agree = Counter((r["panel_class"], r["built_reference_class_v1"]) for r in gene_rows)
    summary = {
        "library_genes": len(genes),
        "cohort_forms": len(cohort),
        "panel_forms": len(panel),
        "ortholog_pool_pairs": len(ortho_gate),
        "ortholog_panel_forms": len(ortho_panel),
        "ortholog_panel_genes": len({r["human_symbol"] for r in ortho_panel}),
        "class_rows": {r["class"]: {k: v for k, v in r.items() if k != "class"} for r in rows},
        "built_reference_subclasses": dict(
            Counter(
                r["built_reference_subclass"] for r in gene_rows if r["built_reference_subclass"]
            )
        ),
        "panel_class_vs_built_reference_class_v1": {
            "same": sum(n for (a, b), n in agree.items() if a == b),
            "different": {f"{a} -> {b}": n for (a, b), n in agree.most_common() if a != b},
        },
        "panel_genes_by_subclass": dict(
            Counter(
                r["built_reference_subclass"]
                for r in gene_rows
                if r["built_reference_subclass"] and r["gene"] in {p["gene"] for p in panel}
            )
        ),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2) + "\n")
    plot(rows)
    for r in rows:
        print(r)
    print(json.dumps(summary["built_reference_subclasses"], indent=1))
    return 0


def _annotate_enrichment_labels(
    ax2,
    drawn: list[str],
    iso_x,
    ortho_x,
    enr_iso: list[float],
    enr_ortho: list[float],
    iso_marker_color: str,
    ortho_marker_color: str,
) -> None:
    """Place fold-enrichment labels cleanly around isoform and ortholog markers."""
    label_bbox = {"facecolor": "white", "edgecolor": "none", "alpha": 0.90, "pad": 1.0}
    for cls_name, xi, xo, ei, eo in zip(drawn, iso_x, ortho_x, enr_iso, enr_ortho, strict=True):
        if cls_name == "GPI":
            # Both panels sit at 2.45x; nudge slightly outward so each sits cleanly above its marker.
            ax2.text(
                xi - 0.05,
                ei + 0.14,
                f"{ei:.2f}x",
                ha="center",
                va="bottom",
                fontsize=8.8,
                fontweight="bold",
                color=iso_marker_color,
            )
            ax2.text(
                xo + 0.05,
                eo + 0.14,
                f"{eo:.2f}x",
                ha="center",
                va="bottom",
                fontsize=8.8,
                fontweight="bold",
                color=ortho_marker_color,
            )
        else:
            for xm, e, col, is_iso in (
                (xi, ei, iso_marker_color, True),
                (xo, eo, ortho_marker_color, False),
            ):
                if e >= 1.0:
                    ax2.text(
                        xm,
                        e + 0.14,
                        f"{e:.2f}x",
                        ha="center",
                        va="bottom",
                        fontsize=8.8,
                        fontweight="bold",
                        color=col,
                    )
                else:
                    # Below 1x: stagger slightly outward and place cleanly below each marker.
                    dx = -0.04 if is_iso else 0.05
                    dy = 0.16 if is_iso else 0.18
                    ax2.text(
                        xm + dx,
                        e - dy,
                        f"{e:.2f}x",
                        ha="center",
                        va="top",
                        fontsize=8.2,
                        fontweight="bold",
                        color=col,
                        bbox=label_bbox,
                        zorder=7,
                    )


def plot(rows: list[dict]) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    from deliverome_analysis.core.plotting import (
        COLORS,
        get_categorical_colors,
        save_figure,
        setup_plotting_style,
    )

    setup_plotting_style()
    drawn = ["type I", "type II", "type III", "GPI", "multipass N-out", "multipass N-in"]
    labels = ["type I", "type II", "type III", "GPI", "multipass\nN-out", "multipass\nN-in"]
    data = {r["class"]: r for r in rows}
    ortho_pool_tot = sum(data[c]["ortholog_pool_pairs"] for c in drawn)
    series = [
        ("Library genes", [data[c]["library_genes"] for c in drawn]),
        ("Gate-passing isoforms", [data[c]["drawable_forms_gate_of_record"] for c in drawn]),
        ("Isoform panel", [data[c]["panel_forms"] for c in drawn]),
        ("Ortholog panel", [data[c]["ortholog_panel_forms"] for c in drawn]),
    ]
    colors = get_categorical_colors(4)
    bar_colors = [colors[0], colors[2], colors[3], colors[1]]
    iso_marker_color = "#4A3998"
    ortho_marker_color = "#1B4A40"

    fig, ax = plt.subplots(figsize=(12.6, 5.9))
    left_top, right_top = 54.0, 4.25
    x = np.arange(len(drawn))
    width = 0.19
    offsets = (-1.5, -0.5, 0.5, 1.5)
    bar_labels: list[tuple[float, float, int]] = []
    for offset, (name, vals), color in zip(offsets, series, bar_colors, strict=True):
        tot = sum(vals)
        share = [100 * v / tot for v in vals]
        bars = ax.bar(
            x + offset * width,
            share,
            width,
            label=f"{name} (n = {tot:,})",
            color=color,
            alpha=0.92,
            zorder=2,
        )
        for bar, v in zip(bars, vals, strict=True):
            bar_labels.append((bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.65, v))

    ax.set_xticks(x, labels)
    ax.set_xlim(-0.55, len(drawn) - 0.45)
    ax.set_ylabel("Share of the six classes (%)")
    ax.set_ylim(0, left_top)
    ax.set_yticks(range(0, 55, 10))
    ax.spines["top"].set_visible(False)

    # Right-hand axis: enrichment vs. uniform draw for both stratified panels.
    ax2 = ax.twinx()
    enr_iso = [data[c]["enrichment_vs_uniform_drawable"] for c in drawn]
    enr_ortho = [data[c]["ortholog_enrichment_vs_uniform_pool"] for c in drawn]
    ax2.axhline(1.0, color="0.55", lw=1.0, ls="--", zorder=1)
    # Render bar counts on ax2 (zorder=4) so the 1x reference line breaks cleanly behind 16 and 17.
    for bx, by_left, v in bar_labels:
        ax2.text(
            bx,
            by_left * (right_top / left_top),
            f"{v:,}",
            ha="center",
            va="bottom",
            fontsize=8.6,
            color=COLORS["dark"],
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.90, "pad": 0.5},
            zorder=4,
        )
    iso_x = x + 0.5 * width
    ortho_x = x + 1.5 * width
    ax2.scatter(
        iso_x,
        enr_iso,
        s=72,
        marker="D",
        color=iso_marker_color,
        edgecolor="white",
        linewidth=1.2,
        zorder=6,
        label="Isoform enrichment vs. uniform draw (right axis)",
    )
    ax2.scatter(
        ortho_x,
        enr_ortho,
        s=68,
        marker="s",
        color=ortho_marker_color,
        edgecolor="white",
        linewidth=1.2,
        zorder=6,
        label=f"Ortholog enrichment vs. uniform pool (n = {ortho_pool_tot:,}; right axis)",
    )
    _annotate_enrichment_labels(
        ax2, drawn, iso_x, ortho_x, enr_iso, enr_ortho, iso_marker_color, ortho_marker_color
    )

    ax2.set_ylabel("Panel / uniform expectation (fold)", color=COLORS["dark"])
    ax2.set_ylim(0, right_top)
    ax2.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(True)
    ax2.spines["right"].set_color("0.4")

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    # Matplotlib fills ncol=3 column-major: col 1 pools, col 2 panels, col 3 enrichments.
    handles = [h1[0], h1[1], h1[2], h1[3], h2[0], h2[1]]
    leg_labels = [l1[0], l1[1], l1[2], l1[3], l2[0], l2[1]]
    ax.legend(
        handles,
        leg_labels,
        frameon=False,
        fontsize=9.4,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=3,
        columnspacing=1.5,
        handletextpad=0.5,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    save_figure(fig, str(FIGURE))
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
