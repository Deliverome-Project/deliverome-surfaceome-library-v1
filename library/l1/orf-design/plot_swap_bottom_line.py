"""The bottom line of barcode swapping in L1 across four codon-diversification scenarios.

Two-panel figure (Panel A: color-coded insert + tag-cassette zoom-in schematic; Panel B: stacked
horizontal bars of modeled wrong-protein integrants + SP-to-SP leader swaps), all from the same
pooled Walton et al. (2024) model (``l1_swap_pool_model.py``, T7 promoter included):

* no codon diversification: ``swap_nothing_diversified_scenario.json``;
* linkers diversified only (p003 tag codons): ``swap_linkers_only_scenario.json``;
* linkers + 20-variant high-frequency human tag palette (order of record):
  ``l1_swap_pool_model_summary.json``;
* linkers + all tags recoded (not chosen: untested per-construct codons):
  ``swap_tags_recoded_scenario.json``.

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


def _n_inserts() -> int:
    return int(json.loads((HERE / "l1_swap_pool_model_summary.json").read_text())["inserts"])


def _scenarios(n_inserts: int) -> tuple[tuple[str, str], ...]:
    return (  # top to bottom
        ("No codon diversification", "swap_nothing_diversified_scenario.json"),
        ("Linkers diversified only\n(fixed p003 tag codons)", "swap_linkers_only_scenario.json"),
        (
            "Linkers + 20-variant tag palette\n(order of record)",
            "l1_swap_pool_model_summary.json",
        ),
        (
            f"All {n_inserts:,} tags recoded\n(not chosen: untested codons)",
            "swap_tags_recoded_scenario.json",
        ),
    )


TEAL = SEQUENTIAL_PALETTES["teal"][3]
RED = COLORS["primary"]
RED_MID = SEQUENTIAL_PALETTES["maroon"][4]
AMBER = COLORS["accent"]
LAVENDER_TEXT = COLORS["info"]
LAVENDER_BORDER = COLORS["quaternary"]
LAVENDER_BG = SEQUENTIAL_PALETTES["lavender"][5]
WARM_BG = COLORS["light"]
WARM_LINE = COLORS["line"]
DIV_BG = SEQUENTIAL_PALETTES["maroon"][5]
DIV_HATCH = SEQUENTIAL_PALETTES["maroon"][4]
PAL_BG = "#E68A92"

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
REGION_CHECK = {
    "background_mislabel": (("background|mislabel|3' tail",), 0.95),
    "background_chimera": (("background|chimera|tag cassette",), 0.85),
}
INSIDE_MIN = 0.6


def load(fname: str) -> dict[str, float]:
    d = json.loads((HERE / fname).read_text())
    frac, regions = d["library_fraction_wrong_protein"], d["wrong_protein_by_block_region"]
    for term, (keys, floor) in REGION_CHECK.items():
        if frac[term] > 1e-4:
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


def _draw_insert_bar(ax, order_vals: dict[str, float]) -> None:
    y0, bh = 0.76, 0.165
    ax.plot([0.01, 0.99], [y0 + bh / 2, y0 + bh / 2], color=WARM_LINE, lw=1.6, zorder=1)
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
    _box(ax, 0.592, y0 + 0.016, 0.095, bh - 0.032, AMBER, edgecolor="white", lw=0.8, rounding=0.008)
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
    ax.annotate(
        "SP-to-SP swap: same mature\nprotein (tracked separately)",
        xy=(0.0725, y0),
        xytext=(0.015, 0.67),
        ha="left",
        va="top",
        fontsize=7.3,
        color=LAVENDER_TEXT,
        arrowprops={"arrowstyle": "->", "color": LAVENDER_BORDER, "lw": 0.9},
    )
    spec_pct = order_vals["Specific partners (siblings, isoforms, orthologs)"]
    tail_pct = order_vals["Constant pre-barcode tail (41 nt, T7 included)"]
    ax.annotate(
        f"Specific partners only\n({spec_pct:.2f}% library-wide)",
        xy=(0.6395, y0),
        xytext=(0.655, 0.61),
        ha="center",
        va="top",
        fontsize=7.7,
        color=COLORS["warning"],
        arrowprops={"arrowstyle": "->", "color": AMBER, "lw": 0.9},
    )
    ax.annotate(
        f"Constant in every construct\n({tail_pct:.1f}% floor unless T7 cut)",
        xy=(0.7975, y0),
        xytext=(0.84, 0.61),
        ha="center",
        va="top",
        fontsize=7.8,
        color=TEAL,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": TEAL, "lw": 0.9},
    )


def _draw_cassette_zoom(ax, n_inserts: int) -> None:
    zx0, zx1 = 0.235, 0.50
    ax.plot([0.145, zx0], [0.76, 0.52], color=DIV_HATCH, lw=0.9, ls=":", zorder=2)
    ax.plot([0.365, zx1], [0.76, 0.52], color=DIV_HATCH, lw=0.9, ls=":", zorder=2)
    ax.text(
        zx0,
        0.565,
        "Tag cassette zoom-in (51 aa = 153 nt):",
        ha="left",
        va="center",
        fontsize=8.3,
        fontweight="bold",
        color=RED,
    )
    segs = (("G4S", 15), ("SpyTag003", 48), ("(G4S)2", 30), ("ALFA", 45), ("G4S", 15))
    scale = (zx1 - zx0) / 153.0
    # mode per segment: "S" shared (solid red), "P" 20-variant palette (dotted mid-red), "D" diversified (hatched)
    rows = (
        ("No diversification", ("S", "S", "S", "S", "S"), "153 nt shared", 0.415),
        ("Linkers only", ("D", "S", "D", "S", "D"), "48 + 45 nt shared", 0.28),
        (
            "Linkers + 20-tag palette (L1)",
            ("D", "P", "D", "P", "D"),
            "1/20 match (≤14 / ≤11 nt)",
            0.145,
        ),
        (f"All {n_inserts:,} tags recoded", ("D", "D", "D", "D", "D"), "0 nt shared", 0.01),
    )
    rh = 0.10
    for rlabel, modes, summary, ry in rows:
        bold_row = "(L1)" in rlabel
        ax.text(
            zx0 - 0.012,
            ry + rh / 2,
            rlabel,
            ha="right",
            va="center",
            fontsize=8.0,
            fontweight="bold" if bold_row else "normal",
            color=COLORS["dark"],
        )
        cx = zx0
        for (sname, nt), mode in zip(segs, modes, strict=True):
            sw = nt * scale
            if mode == "S":
                _box(ax, cx, ry, sw, rh, RED, edgecolor="white", lw=0.7, rounding=0.004)
                if nt >= 30:
                    ax.text(
                        cx + sw / 2,
                        ry + rh / 2,
                        sname,
                        ha="center",
                        va="center",
                        fontsize=7.2,
                        fontweight="bold",
                        color="white",
                        zorder=6,
                    )
            elif mode == "P":
                _box(ax, cx, ry, sw, rh, PAL_BG, edgecolor=RED, lw=0.8, hatch="...")
                if nt >= 30:
                    ax.text(
                        cx + sw / 2,
                        ry + rh / 2,
                        sname,
                        ha="center",
                        va="center",
                        fontsize=7.1,
                        fontweight="bold",
                        color=COLORS["dark"],
                        zorder=6,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8, "alpha": 0.9},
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
                        fontsize=7.0,
                        color=COLORS["dark"],
                        zorder=6,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8, "alpha": 0.88},
                    )
            cx += sw
        ax.text(
            zx1 + 0.012,
            ry + rh / 2,
            summary,
            ha="left",
            va="center",
            fontsize=7.8,
            color=RED
            if bold_row or ("shared" in summary and "0 nt" not in summary)
            else COLORS["neutral"],
            fontweight="bold" if bold_row else "normal",
        )
    ax.legend(
        handles=[
            Patch(facecolor=RED, edgecolor="white", label="1 fixed sequence (100% shared)"),
            Patch(
                facecolor=PAL_BG,
                edgecolor=RED,
                hatch="...",
                label="20-variant high-freq human palette (1/20)",
            ),
            Patch(
                facecolor=DIV_BG,
                edgecolor=DIV_HATCH,
                hatch="////",
                label="Per-construct diversified codons",
            ),
        ],
        loc="lower right",
        bbox_to_anchor=(0.99, 0.02),
        frameon=False,
        fontsize=7.8,
        handlelength=1.4,
        labelspacing=0.4,
    )


def _draw_schematic_panel(ax, n_inserts: int, order_vals: dict[str, float]) -> None:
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
    _draw_insert_bar(ax, order_vals)
    _draw_cassette_zoom(ax, n_inserts)


def _draw_bars_panel(ax, data: list[tuple[str, dict[str, float]]], n_inserts: int) -> None:
    ys = list(range(len(data)))[::-1]
    xmax = max(v["total"] for _n, v in data)
    for y, (name, v) in zip(ys, data, strict=True):
        left, beside = 0.0, []
        for label, colour, _terms in SEGMENTS:
            w = v[label]
            ax.barh(y, w, left=left, height=0.58, color=colour, edgecolor="white", linewidth=0.8)
            if w >= INSIDE_MIN:
                ax.text(
                    left + w / 2,
                    y,
                    f"{w:.2f}%",
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=9.3,
                    fontweight="bold",
                )
            else:
                short = label.split(" (")[0].lower()
                beside.append(f"{short} {w:.2f}%")
            left += w
        is_order = "order of record" in name
        ax.text(
            left + 0.10,
            y + 0.05,
            f"{v['total']:.2f}%",
            ha="left",
            va="bottom",
            fontsize=11.5,
            fontweight="bold",
            color=RED if is_order else COLORS["dark"],
        )
        sp_note = f"+ {v['leader_swap']:.2f}% SP swaps"
        sub_line = ("; ".join(beside) + "  ·  " + sp_note) if beside else sp_note
        ax.text(
            left + 0.10,
            y - 0.06,
            sub_line,
            ha="left",
            va="top",
            fontsize=7.9,
            color=COLORS["dark"] if is_order else COLORS["neutral"],
        )
    ax.set_yticks(ys, [n for n, _v in data])
    for tick, (name, _v) in zip(ax.get_yticklabels(), data, strict=True):
        if "order of record" in name:
            tick.set_fontweight("bold")
    ax.set_xlim(0, xmax * 1.68)
    ax.set_ylim(-0.55, len(data) - 0.42)
    ax.set_xlabel("Integrants whose barcode names the wrong protein (%)", fontsize=10.5, labelpad=6)
    ax.grid(axis="y", visible=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(
        -0.31,
        1.27,
        f"B  Modeled wrong-protein integrants across the {n_inserts:,}-construct pool (%)",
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
        fontsize=8.5,
        handlelength=1.2,
        columnspacing=1.1,
    )


def main() -> int:
    setup_plotting_style()
    n_inserts = _n_inserts()
    data = [(name, load(f)) for name, f in _scenarios(n_inserts)]
    fig = create_figure(figsize=(10.6, 7.4))[0]
    fig.clf()
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.28, 1.15], hspace=0.38, figure=fig)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1])
    order_vals = next(v for name, v in data if "order of record" in name)
    _draw_schematic_panel(ax_top, n_inserts, order_vals)
    _draw_bars_panel(ax_bot, data, n_inserts)
    fig.subplots_adjust(left=0.25, right=0.97, top=0.96, bottom=0.09)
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
