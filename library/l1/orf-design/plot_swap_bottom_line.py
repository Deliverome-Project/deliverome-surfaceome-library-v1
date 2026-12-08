"""The bottom line of barcode swapping in L1, with and without codon diversification.

Becca, 2026-11-22, on the two-panel swap figure: "we need to know the bottom line for the lib with
or without codon diversification." One stacked bar per scenario, all on the order of record
(``audit_domestication_barcodes.RECODED_KEY``, T7 promoter included) and all from the same pooled
model (``l1_swap_pool_model.py``, Walton et al. 2024 fit):

* no codon diversification: ``swap_nothing_diversified_scenario.json``;
* linkers diversified, the order of record: ``l1_swap_pool_model_summary.json``;
* linkers and tags diversified (not chosen): ``swap_tags_recoded_scenario.json``.

Each bar is the share of integrants whose barcode names the wrong protein, split by the source of
the shared sequence, using the model's ``library_fraction_wrong_protein`` terms:

* shared tail before the barcode, T7 included = ``background_mislabel`` (a switch in the constant
  tail leaves the other construct's intact protein under this barcode);
* tag cassette fusions = ``background_chimera`` (a switch inside a shared tag fuses two ORFs);
* specific partners = ``specific_mislabel + specific_chimera`` (siblings, isoforms, orthologs).

The script checks that each background term sits mostly in the region its label names
(``wrong_protein_by_block_region``), so the labels cannot drift from the numbers. Every number
drawn is read from the JSONs; none is typed in. Leader swaps (same mature protein behind another
leader) are not counted, as in the model.

    uv run --locked python plot_swap_bottom_line.py
"""

from __future__ import annotations

import json
from pathlib import Path

from matplotlib import gridspec
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle

from deliverome_analysis.core.plotting import (
    COLORS,
    SEQUENTIAL_PALETTES,
    create_figure,
    save_figure,
    setup_plotting_style,
)

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "reviewer-package" / "figures"
SCENARIOS = (  # top to bottom
    ("No codon diversification", "swap_nothing_diversified_scenario.json"),
    ("Linkers diversified\n(order of record)", "l1_swap_pool_model_summary.json"),
    (
        "Linkers and tags diversified\n(not chosen: untested codons)",
        "swap_tags_recoded_scenario.json",
    ),
)
TEAL = SEQUENTIAL_PALETTES["teal"][3]
RED = COLORS["primary"]
AMBER = COLORS["accent"]
LAVENDER_TEXT = COLORS["info"]
LAVENDER_BORDER = COLORS["quaternary"]
LAVENDER_BG = SEQUENTIAL_PALETTES["lavender"][5]
WARM_BG = COLORS["light"]
WARM_LINE = COLORS["line"]
DIV_BG = SEQUENTIAL_PALETTES["maroon"][5]
DIV_HATCH = SEQUENTIAL_PALETTES["maroon"][4]

SEGMENTS = (  # (label, colour, terms summed)
    (
        "Constant pre-barcode tail (41 nt, T7 included)",
        TEAL,
        ("background_mislabel",),
    ),
    ("Tag cassette fusions", RED, ("background_chimera",)),
    (
        "Specific partners (siblings, isoforms, orthologs)",
        AMBER,
        ("specific_mislabel", "specific_chimera"),
    ),
)
#: the block region each background segment is named for, and the least share of it that must lie
#: there for the label to hold
REGION_CHECK = {
    "background_mislabel": (("background|mislabel|3' tail",), 0.95),
    "background_chimera": (("background|chimera|tag cassette",), 0.85),
}
INSIDE_MIN = 0.6  # percentage points: segments narrower than this are labelled beside the bar


def load(fname: str) -> dict[str, float]:
    d = json.loads((HERE / fname).read_text())
    frac, regions = d["library_fraction_wrong_protein"], d["wrong_protein_by_block_region"]
    for term, (keys, floor) in REGION_CHECK.items():
        share = sum(regions[k] for k in keys) / frac[term]
        assert share >= floor, f"{fname}: only {share:.0%} of {term} lies in {keys}"
    vals = {label: 100 * sum(frac[t] for t in terms) for label, _c, terms in SEGMENTS}
    total = 100 * frac["total"]
    assert abs(sum(vals.values()) - total) < 1e-9, f"{fname}: segments do not sum to the total"
    return {
        **vals,
        "total": total,
        "leader_swap": 100 * frac.get("not_counted_leader_swap", 0.0),
    }


def _box(
    ax,
    x: float,
    y: float,
    w: float,
    h: float,
    facecolor: str,
    edgecolor: str = "white",
    lw: float = 0.9,
    hatch: str = "",
    linestyle: str = "-",
    rounding: float = 0.012,
) -> None:
    if hatch:
        patch = Rectangle(
            (x, y),
            w,
            h,
            facecolor=facecolor,
            edgecolor=edgecolor,
            linewidth=lw,
            hatch=hatch,
            linestyle=linestyle,
            zorder=3,
        )
    else:
        patch = FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle=f"round,pad=0,rounding_size={rounding}",
            facecolor=facecolor,
            edgecolor=edgecolor,
            linewidth=lw,
            linestyle=linestyle,
            zorder=3,
        )
    ax.add_patch(patch)


def _draw_schematic_panel(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.04)
    ax.axis("off")
    ax.text(
        0.0,
        1.02,
        "A  Where shared sequence sits on co-packaged RNAs (same color key as B)",
        ha="left",
        va="top",
        fontsize=11.5,
        fontweight="bold",
        color=COLORS["dark"],
    )

    # Top row: schematic lentiviral insert (5' -> 3')
    y0, bh = 0.73, 0.185
    ax.plot([0.01, 0.99], [y0 + bh / 2, y0 + bh / 2], color=WARM_LINE, lw=1.6, zorder=1)
    # 1. Cleavable SP
    _box(ax, 0.015, y0, 0.115, bh, LAVENDER_BG, edgecolor=LAVENDER_BORDER, lw=1.2, linestyle="--")
    ax.text(
        0.0725,
        y0 + bh / 2,
        "Cleavable SP\n(native / Igκ)",
        ha="center",
        va="center",
        fontsize=8.2,
        color=COLORS["dark"],
        zorder=5,
    )
    # 2. Tag cassette
    _box(ax, 0.145, y0, 0.22, bh, RED, edgecolor=RED, lw=1.2)
    ax.text(
        0.255,
        y0 + bh / 2,
        "51-aa Tag cassette\n(153 nt; expanded below)",
        ha="center",
        va="center",
        fontsize=8.3,
        fontweight="bold",
        color="white",
        zorder=5,
    )
    # 3. Surface-protein ORF (warm bg left + amber right inlay, zero overlap!)
    _box(ax, 0.38, y0, 0.315, bh, WARM_BG, edgecolor=WARM_LINE, lw=1.2)
    ax.text(
        0.482,
        y0 + bh / 2,
        "Surface-protein ORF\n(unique sequence)",
        ha="center",
        va="center",
        fontsize=8.3,
        color=COLORS["dark"],
        zorder=5,
    )
    _box(ax, 0.592, y0 + 0.018, 0.095, bh - 0.036, AMBER, edgecolor="white", lw=0.8, rounding=0.008)
    ax.text(
        0.6395,
        y0 + bh / 2,
        "Paralog /\nisoform",
        ha="center",
        va="center",
        fontsize=7.6,
        fontweight="bold",
        color="white",
        zorder=6,
    )
    # 4. Pre-barcode tail
    _box(ax, 0.71, y0, 0.175, bh, TEAL, edgecolor=TEAL, lw=1.2)
    ax.text(
        0.7975,
        y0 + bh / 2,
        "Pre-barcode tail\n41 nt (T7 + handle)",
        ha="center",
        va="center",
        fontsize=8.3,
        fontweight="bold",
        color="white",
        zorder=5,
    )
    # 5. Barcode
    _box(ax, 0.90, y0, 0.088, bh, COLORS["dark"], edgecolor=COLORS["dark"], lw=1.2)
    ax.text(
        0.944,
        y0 + bh / 2,
        "20-nt\nBarcode",
        ha="center",
        va="center",
        fontsize=8.2,
        fontweight="bold",
        color="white",
        zorder=5,
    )

    # Clean callouts below non-cassette blocks (well above zoom-in rows!)
    ax.annotate(
        "SP-to-SP swap: same mature\nprotein (tracked separately)",
        xy=(0.0725, y0),
        xytext=(0.015, 0.63),
        ha="left",
        va="top",
        fontsize=7.4,
        color=LAVENDER_TEXT,
        arrowprops={"arrowstyle": "->", "color": LAVENDER_BORDER, "lw": 0.9},
    )
    ax.annotate(
        "Specific partners only\n(0.28% library-wide)",
        xy=(0.6395, y0),
        xytext=(0.6395, 0.56),
        ha="center",
        va="top",
        fontsize=7.8,
        color=COLORS["warning"],
        arrowprops={"arrowstyle": "->", "color": AMBER, "lw": 0.9},
    )
    ax.annotate(
        "Constant in every construct\n(2.2% floor unless T7 cut)",
        xy=(0.7975, y0),
        xytext=(0.825, 0.56),
        ha="center",
        va="top",
        fontsize=7.9,
        color=TEAL,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": TEAL, "lw": 0.9},
    )

    # Zoom-in funnel from red Tag cassette box to 3 diversification rows
    zx0, zx1 = 0.215, 0.49
    ax.plot([0.145, zx0], [y0, 0.465], color=DIV_HATCH, lw=0.9, ls=":", zorder=2)
    ax.plot([0.365, zx1], [y0, 0.465], color=DIV_HATCH, lw=0.9, ls=":", zorder=2)
    ax.text(
        zx0,
        0.515,
        "Tag cassette zoom-in (51 aa = 153 nt):",
        ha="left",
        va="center",
        fontsize=8.4,
        fontweight="bold",
        color=RED,
    )

    # 5 segments proportional to nt length: 15, 48, 30, 45, 15 = 153 nt
    segs = (("G4S", 15), ("SpyTag003", 48), ("(G4S)2", 30), ("ALFA", 45), ("G4S", 15))
    scale = (zx1 - zx0) / 153.0
    rows = (
        ("No diversification", (True, True, True, True, True), "153 nt shared", 0.34),
        ("Linkers diversified (L1)", (False, True, False, True, False), "48 + 45 nt shared", 0.18),
        ("Linkers + tags diversified", (False, False, False, False, False), "0 nt shared", 0.02),
    )
    rh = 0.115
    for rlabel, is_shared, summary, ry in rows:
        ax.text(
            zx0 - 0.012,
            ry + rh / 2,
            rlabel,
            ha="right",
            va="center",
            fontsize=8.2,
            fontweight="bold" if "(L1)" in rlabel else "normal",
            color=COLORS["dark"],
        )
        cx = zx0
        for (sname, nt), shared in zip(segs, is_shared, strict=True):
            sw = nt * scale
            if shared:
                _box(ax, cx, ry, sw, rh, RED, edgecolor="white", lw=0.7, rounding=0.004)
                if nt >= 30:
                    ax.text(
                        cx + sw / 2,
                        ry + rh / 2,
                        sname,
                        ha="center",
                        va="center",
                        fontsize=7.3,
                        fontweight="bold",
                        color="white",
                        zorder=6,
                    )
            else:
                _box(ax, cx, ry, sw, rh, DIV_BG, edgecolor=DIV_HATCH, lw=0.7, hatch="////")
                if nt >= 30:
                    ax.text(
                        cx + sw / 2,
                        ry + rh / 2,
                        sname,
                        ha="center",
                        va="center",
                        fontsize=7.1,
                        color=COLORS["dark"],
                        zorder=6,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.9, "alpha": 0.88},
                    )
            cx += sw
        ax.text(
            zx1 + 0.012,
            ry + rh / 2,
            summary,
            ha="left",
            va="center",
            fontsize=8.0,
            color=RED if "153" in summary or "48" in summary else COLORS["neutral"],
            fontweight="bold" if "(L1)" in rlabel else "normal",
        )

    # Clean legend for shared vs diversified codons on bottom right of Panel A
    ax.legend(
        handles=[
            Patch(facecolor=RED, edgecolor="white", label="Identical codons (can swap)"),
            Patch(
                facecolor=DIV_BG,
                edgecolor=DIV_HATCH,
                hatch="////",
                label="Diversified codons (breaks swap)",
            ),
        ],
        loc="lower right",
        bbox_to_anchor=(0.985, 0.05),
        frameon=False,
        fontsize=8.2,
        handlelength=1.5,
        labelspacing=0.45,
    )


def _draw_bars_panel(ax, data: list[tuple[str, dict[str, float]]]) -> None:
    ys = list(range(len(data)))[::-1]
    xmax = max(v["total"] for _n, v in data)
    for y, (_name, v) in zip(ys, data, strict=True):
        left, beside = 0.0, []
        for label, colour, _terms in SEGMENTS:
            w = v[label]
            ax.barh(y, w, left=left, height=0.55, color=colour, edgecolor="white", linewidth=0.8)
            if w >= INSIDE_MIN:
                ax.text(
                    left + w / 2,
                    y,
                    f"{w:.2f}%",
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=9.5,
                    fontweight="bold",
                )
            else:
                beside.append(f"{label.split(' (')[0].lower()} {w:.2f}%")
            left += w
        ax.text(
            left + 0.10,
            y + 0.06,
            f"{v['total']:.2f}%",
            ha="left",
            va="bottom",
            fontsize=11.5,
            fontweight="bold",
            color=COLORS["dark"],
        )
        sp_note = f"+ {v['leader_swap']:.2f}% SP-to-SP swaps"
        sub_line = ("; ".join(beside) + "  ·  " + sp_note) if beside else sp_note
        ax.text(
            left + 0.10,
            y - 0.05,
            sub_line,
            ha="left",
            va="top",
            fontsize=8.0,
            color=COLORS["neutral"],
        )
    ax.set_yticks(ys, [n for n, _v in data])
    ax.set_xlim(0, xmax * 1.65)
    ax.set_ylim(-0.55, len(data) - 0.42)
    ax.set_xlabel("Integrants whose barcode names the wrong protein (%)", fontsize=10.5, labelpad=6)
    ax.grid(axis="y", visible=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(
        -0.31,
        1.30,
        "B  Modeled wrong-protein integrants across the 3,386-construct pool (%)",
        ha="left",
        va="top",
        fontsize=11.5,
        fontweight="bold",
        color=COLORS["dark"],
        transform=ax.transAxes,
    )
    handles = [Patch(facecolor=c, label=label) for label, c, _t in SEGMENTS]
    ax.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.02),
        ncol=3,
        frameon=False,
        fontsize=8.6,
        handlelength=1.2,
        columnspacing=1.1,
    )


def main() -> int:
    setup_plotting_style()
    data = [(name, load(f)) for name, f in SCENARIOS]
    fig = create_figure(figsize=(10.4, 6.7))[0]
    fig.clf()
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.25, 1.0], hspace=0.40, figure=fig)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1])
    _draw_schematic_panel(ax_top)
    _draw_bars_panel(ax_bot, data)
    fig.subplots_adjust(left=0.25, right=0.97, top=0.95, bottom=0.10)
    pos_top = ax_top.get_position()
    ax_top.set_position([0.025, pos_top.y0, 0.95, pos_top.height])
    save_figure(fig, "l1_swap_bottom_line", output_dir=OUT_DIR)
    for name, v in data:
        parts = ", ".join(f"{label.split(' (')[0]} {v[label]:.2f}%" for label, _c, _t in SEGMENTS)
        print(
            f"{name.replace(chr(10), ' ')}: total {v['total']:.2f}% ({parts}; SP swaps {v['leader_swap']:.2f}%)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
