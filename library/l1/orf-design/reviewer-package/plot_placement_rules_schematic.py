# ruff: noqa: RUF001
"""Five-panel schematic of L1 tag placement rules by membrane topology.

Reads live CDS counts from ``l1_tag_paths.tsv`` and ``constructs_l1_*.tsv`` so the
figure always agrees with the committed order of record.

    uv run --locked python plot_placement_rules_schematic.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Rectangle

from deliverome_analysis.core.plotting import (
    COLORS,
    SEQUENTIAL_PALETTES,
    save_figure,
    setup_plotting_style,
)

HERE = Path(__file__).resolve().parent
S4E9 = HERE.parent
OUT_DIR = HERE / "figures"
BASENAME = "placement_rules_schematic"

INK = COLORS["dark"]
GREY = COLORS["neutral"]
PROTEIN = COLORS["primary"]
CASSETTE = COLORS["secondary"]
LEADER = COLORS["accent"]
MEMBRANE = SEQUENTIAL_PALETTES["amber"][5]
MEM_EDGE = SEQUENTIAL_PALETTES["amber"][3]
GPI_COLOR = COLORS["highlight"] if "highlight" in COLORS else "#8E44AD"


def load_counts() -> dict[str, object]:
    paths = list(csv.DictReader((S4E9 / "l1_tag_paths.tsv").open(), delimiter="\t"))
    nterm = list(csv.DictReader((S4E9 / "constructs_l1_nterm.tsv").open(), delimiter="\t"))
    mp = list(csv.DictReader((S4E9 / "constructs_l1_multipass.tsv").open(), delimiter="\t"))
    t3 = list(csv.DictReader((S4E9 / "constructs_l1_type3.tsv").open(), delimiter="\t"))
    ct_all = list(csv.DictReader((S4E9 / "constructs_l1_cterm.tsv").open(), delimiter="\t"))
    ct = [r for r in ct_all if "snorkel" not in r.get("placement", "").lower()]
    intl = list(csv.DictReader((S4E9 / "constructs_l1_internal.tsv").open(), delimiter="\t"))
    gpi_genes = {
        r["gene_symbol"]
        for r in csv.DictReader((S4E9 / "gpi_set.tsv").open(), delimiter="\t")
        if r.get("gpi_anchored") == "1"
    }
    ct_native = sum(1 for r in ct if r.get("placement") == "C-terminal")
    ct_moved = len(ct) - ct_native

    def _by_set(rows: list[dict[str, str]]) -> dict[str, int]:
        seen: dict[str, str] = {}
        for r in rows:
            did = r.get("design_id") or r.get("candidate_id") or ""
            seen[did] = r.get("candidate_set", "")
        return {
            "library_reference": sum(
                1 for v in seen.values() if v in ("library_reference", "giant_truncation")
            ),
            "isoform": sum(1 for v in seen.values() if v == "isoform"),
            "ortholog": sum(1 for v in seen.values() if v in ("ortholog", "chimera")),
            "total": len(seen),
        }

    return {
        "nterm_built": len(nterm),
        "nterm_native": sum(1 for r in nterm if r.get("arm") == "native_site"),
        "nterm_igk": sum(1 for r in nterm if r.get("arm") == "igk_swap"),
        "nterm_gpi": sum(1 for r in nterm if r.get("gene_symbol") in gpi_genes),
        "mp_built": len(mp),
        "mp_igk": sum(1 for r in mp if r.get("design") == "igk_tag"),
        "t3_built": len(t3),
        "t3_alone": sum(1 for r in t3 if r.get("design") == "tag_alone"),
        "t3_igk": sum(1 for r in t3 if r.get("design") == "igk_tag"),
        "ct_built": len(ct),
        "ct_native": ct_native,
        "ct_moved": ct_moved,
        "int_built_cds": len({r["design_id"] for r in intl}),
        "int_loops": len(intl),
        "snorkels": sum(1 for r in ct_all if "snorkel" in r.get("placement", "").lower()),
        "overrides": sum(1 for r in paths if (r.get("lane_override") or "").strip()),
        "by_set": {
            "1. N after SP": _by_set(nterm),
            "2. Multipass": _by_set(mp),
            "3. Type III": _by_set(t3),
            "4. C-terminal": _by_set(ct),
            "5. Internal": _by_set(intl),
        },
    }


def draw_helix(
    ax, x: float, y0: float = -0.78, y1: float = 0.78, w: float = 0.34, color: str = PROTEIN
) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y0),
            w,
            y1 - y0,
            boxstyle="round,pad=0.03,rounding_size=0.14",
            facecolor=color,
            edgecolor="white",
            linewidth=0.9,
            zorder=4,
        )
    )


def draw_cassette(ax, x: float, y: float, w: float = 1.05, h: float = 0.44) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - h / 2),
            w,
            h,
            boxstyle="round,pad=0.02,rounding_size=0.10",
            facecolor=CASSETTE,
            edgecolor="white",
            linewidth=1.1,
            zorder=6,
        )
    )
    ax.text(
        x,
        y,
        "Tag",
        ha="center",
        va="center",
        color="white",
        fontsize=11.0,
        fontweight="bold",
        zorder=7,
    )


def draw_cleaved_leader(
    ax, x: float, y: float, label: str, w: float = 0.78, h: float = 0.40, color: str = GREY
) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - h / 2),
            w,
            h,
            boxstyle="round,pad=0.02,rounding_size=0.08",
            facecolor="white",
            edgecolor=color,
            linewidth=1.3,
            linestyle="--",
            zorder=5,
        )
    )
    ax.text(
        x,
        y,
        label,
        ha="center",
        va="center",
        color=color,
        fontsize=10.2,
        fontweight="bold",
        zorder=6,
    )


def draw_arc(
    ax, x0: float, x1: float, y_base: float, height: float, color: str = PROTEIN, lw: float = 2.2
) -> None:
    t = np.linspace(0, np.pi, 60)
    xm = 0.5 * (x0 + x1)
    xr = 0.5 * (x1 - x0)
    xs = xm - xr * np.cos(t)
    ys = y_base + height * np.sin(t)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", zorder=3)


def draw_panel_frame(ax, title: str, count_line: str, rule_line: str) -> None:
    ax.set_xlim(-2.15, 2.15)
    ax.set_ylim(-2.50, 2.85)
    ax.axis("off")
    # Lipid bilayer band
    ax.add_patch(
        Rectangle(
            (-2.08, -0.68), 4.16, 1.36, facecolor=MEMBRANE, edgecolor="none", alpha=0.42, zorder=1
        )
    )
    ax.plot([-2.08, 2.08], [0.68, 0.68], color=MEM_EDGE, lw=1.1, alpha=0.85, zorder=2)
    ax.plot([-2.08, 2.08], [-0.68, -0.68], color=MEM_EDGE, lw=1.1, alpha=0.85, zorder=2)
    # Header above diagram
    ax.text(0, 2.72, title, ha="center", va="top", fontsize=12.8, fontweight="bold", color=INK)
    ax.text(
        0, 2.26, count_line, ha="center", va="top", fontsize=11.2, color=CASSETTE, fontweight="bold"
    )
    # Concise rule caption below diagram
    ax.text(0, -1.52, rule_line, ha="center", va="top", fontsize=10.4, color=INK, linespacing=1.36)


def draw_cut_arrow(ax, x: float, color: str) -> None:
    ax.annotate(
        "",
        xy=(x, 1.56),
        xytext=(x, 1.84),
        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.3},
    )
    ax.text(
        x, 1.87, "cut", ha="center", va="bottom", fontsize=9.4, color=color, fontweight="semibold"
    )


def _draw_n_after_sp(ax, c: dict[str, int]) -> None:
    draw_panel_frame(
        ax,
        "1. N after SP",
        f"{c['nterm_built']:,} built CDSs",
        f"Native SP ({c['nterm_native']:,}) or Igκ ({c['nterm_igk']})\nIncludes {c['nterm_gpi']:,} GPI CDSs",
    )
    draw_helix(ax, 0.42)
    ax.plot([0.42, 0.42, -0.30], [0.78, 1.36, 1.36], color=PROTEIN, lw=2.4, zorder=3)
    draw_cassette(ax, -0.52, 1.36, w=0.98)
    draw_cleaved_leader(ax, -1.56, 1.36, "SP", w=0.68, color=GREY)
    ax.plot([-1.19, -1.04], [1.36, 1.36], color=GREY, lw=1.3, ls=":", zorder=4)
    draw_cut_arrow(ax, -1.11, GREY)
    ax.plot([0.42, 0.42, 1.02], [-0.78, -1.18, -1.18], color=PROTEIN, lw=2.4, zorder=3)
    ax.text(
        1.14, -1.18, "C", ha="left", va="center", fontsize=11.0, fontweight="bold", color=PROTEIN
    )
    ax.text(
        -2.02,
        0.74,
        "Extracellular",
        ha="left",
        va="bottom",
        fontsize=9.2,
        color=GREY,
        style="italic",
    )
    ax.text(
        -2.02, -0.76, "Cytoplasmic", ha="left", va="top", fontsize=9.2, color=GREY, style="italic"
    )


def _draw_multipass(ax, c: dict[str, int]) -> None:
    draw_panel_frame(
        ax,
        "2. Multipass (N-out)",
        f"{c['mp_built']:,} built CDSs",
        f"Cleaved Igκ + tag ({c['mp_igk']}/{c['mp_built']})\nAssists TM1 translocation",
    )
    xs = [-0.48, 0.22, 0.92]
    for x in xs:
        draw_helix(ax, x)
    draw_arc(ax, xs[0], xs[1], -0.78, -0.40)
    draw_arc(ax, xs[1], xs[2], 0.78, 0.42)
    ax.plot([xs[0], xs[0]], [0.78, 1.36], color=PROTEIN, lw=2.4, zorder=3)
    draw_cassette(ax, -0.54, 1.36, w=0.98)
    draw_cleaved_leader(ax, -1.56, 1.36, "Igκ", w=0.72, color=LEADER)
    ax.plot([-1.18, -1.05], [1.36, 1.36], color=LEADER, lw=1.3, ls=":", zorder=4)
    draw_cut_arrow(ax, -1.11, LEADER)
    ax.plot([xs[2], xs[2], 1.42], [-0.78, -1.18, -1.18], color=PROTEIN, lw=2.4, zorder=3)
    ax.text(
        1.52, -1.18, "C", ha="left", va="center", fontsize=11.0, fontweight="bold", color=PROTEIN
    )


def _draw_type3(ax, c: dict[str, int]) -> None:
    draw_panel_frame(
        ax,
        "3. Type III (1-TM N-out)",
        f"{c['t3_built']} built CDSs",
        f"Cleaved Igκ + tag ({c['t3_igk']}/{c['t3_built']})\n{c['t3_alone']} dual-topology after Met1",
    )
    draw_helix(ax, 0.42)
    ax.plot([0.42, 0.42, -0.30], [0.78, 1.36, 1.36], color=PROTEIN, lw=2.4, zorder=3)
    draw_cassette(ax, -0.52, 1.36, w=0.98)
    draw_cleaved_leader(ax, -1.56, 1.36, "Igκ", w=0.72, color=LEADER)
    ax.plot([-1.18, -1.04], [1.36, 1.36], color=LEADER, lw=1.3, ls=":", zorder=4)
    draw_cut_arrow(ax, -1.11, LEADER)
    ax.plot([0.42, 0.42, 1.02], [-0.78, -1.18, -1.18], color=PROTEIN, lw=2.4, zorder=3)
    ax.text(
        1.14, -1.18, "C", ha="left", va="center", fontsize=11.0, fontweight="bold", color=PROTEIN
    )


def _draw_breakdown_barplot(ax, c: dict[str, object]) -> None:
    by_set: dict[str, dict[str, int]] = c["by_set"]  # type: ignore[assignment]
    labels = list(by_set.keys())
    y = np.arange(len(labels))[::-1]
    refs = np.array([by_set[k]["library_reference"] for k in labels])
    isos = np.array([by_set[k]["isoform"] for k in labels])
    orts = np.array([by_set[k]["ortholog"] for k in labels])
    totals = refs + isos + orts
    total_built = int(totals.sum())

    bar_h = 0.56
    ax.barh(y, refs, height=bar_h, color=PROTEIN, edgecolor="white", lw=0.6, label="Human ref")
    ax.barh(
        y, isos, left=refs, height=bar_h, color=CASSETTE, edgecolor="white", lw=0.6, label="Isoform"
    )
    ax.barh(
        y,
        orts,
        left=refs + isos,
        height=bar_h,
        color=LEADER,
        edgecolor="white",
        lw=0.6,
        label="Mouse + chimera",
    )
    for yi, tot in zip(y, totals, strict=True):
        ax.text(
            tot + 28,
            yi,
            f"{tot:,}",
            va="center",
            ha="left",
            fontsize=9.6,
            fontweight="bold",
            color=INK,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.8, color=INK, fontweight="medium")
    ax.set_xlim(0, 1650)
    ax.set_xticks([0, 500, 1000, 1500])
    ax.tick_params(axis="x", labelsize=9.2, colors=GREY)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Built CDSs", fontsize=9.8, color=INK, labelpad=4)
    # Match two-line header style of Panels 1-5
    ax.text(
        0.42,
        1.19,
        "Built CDSs by set",
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=12.8,
        fontweight="bold",
        color=INK,
    )
    ax.text(
        0.42,
        1.07,
        f"n = {total_built:,} ({int(refs.sum()):,} ref · {int(isos.sum())} iso · {int(orts.sum())} ort/chi)",
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=10.2,
        fontweight="bold",
        color=CASSETTE,
    )
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color(GREY)
    ax.spines["bottom"].set_color(GREY)
    ax.grid(axis="x", linestyle=":", alpha=0.45, color=GREY)
    ax.set_axisbelow(True)
    ax.legend(
        loc="lower right",
        frameon=False,
        fontsize=9.2,
        handlelength=1.1,
        handletextpad=0.4,
        borderaxespad=0.3,
    )


def main() -> int:
    setup_plotting_style()
    c = load_counts()

    fig = plt.figure(figsize=(11.8, 7.3))
    gs = fig.add_gridspec(2, 3, hspace=0.26, wspace=0.18)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])
    ax4 = fig.add_subplot(gs[1, 0])
    ax5 = fig.add_subplot(gs[1, 1])
    ax6 = fig.add_subplot(gs[1, 2])

    _draw_n_after_sp(ax1, c)
    _draw_multipass(ax2, c)
    _draw_type3(ax3, c)

    # 4. C-terminal (Type II / C-out)
    draw_panel_frame(
        ax4,
        "4. C-terminal",
        f"{c['ct_built']} built CDSs",
        f"Native C-terminus ({c['ct_native']:,})\n{c['ct_moved']:,} stalk / pre-furin moves",
    )
    draw_helix(ax4, -0.15)
    ax4.plot([-0.15, -0.15, -0.78], [-0.78, -1.24, -1.24], color=PROTEIN, lw=2.4, zorder=3)
    ax4.text(
        -0.90, -1.24, "N", ha="right", va="center", fontsize=11.0, fontweight="bold", color=PROTEIN
    )
    ax4.plot([-0.15, -0.15, 0.58], [0.78, 1.32, 1.32], color=PROTEIN, lw=2.4, zorder=3)
    draw_cassette(ax4, 0.88, 1.32, w=1.02)
    ax4.text(
        -2.02,
        0.74,
        "Extracellular",
        ha="left",
        va="bottom",
        fontsize=9.2,
        color=GREY,
        style="italic",
    )
    ax4.text(
        -2.02, -0.76, "Cytoplasmic", ha="left", va="top", fontsize=9.2, color=GREY, style="italic"
    )

    # 5. Internal loops (+ optional C-terminal snorkel)
    draw_panel_frame(
        ax5,
        "5. Internal loops (+ snorkel)",
        f"{c['int_built_cds']} built CDSs",
        f"1–3 ranked loops ({c['int_loops']:,} arms)\n+ {c['snorkels']} C-term snorkels (companion)",
    )
    ixs = [-1.42, -0.82, -0.22, 0.38]
    for x in ixs:
        draw_helix(ax5, x, w=0.27)
    draw_arc(ax5, ixs[0], ixs[1], 0.78, 0.56)
    draw_arc(ax5, ixs[1], ixs[2], -0.78, -0.34)
    draw_arc(ax5, ixs[2], ixs[3], 0.78, 0.36)
    draw_cassette(ax5, -1.12, 1.40, w=0.88, h=0.40)
    ax5.plot([ixs[0], ixs[0], -1.78], [-0.78, -1.16, -1.16], color=PROTEIN, lw=2.2, zorder=3)
    ax5.text(
        -1.86, -1.16, "N", ha="right", va="center", fontsize=10.5, fontweight="bold", color=PROTEIN
    )
    # Dashed cytoplasmic C-terminal linker leading into the optional snorkel TM helix + extracellular Tag
    snorkel_x = 1.32
    ax5.plot(
        [ixs[3], ixs[3], snorkel_x, snorkel_x],
        [-0.78, -1.16, -1.16, -0.78],
        color=LEADER,
        lw=2.0,
        ls="--",
        zorder=3,
    )
    ax5.text(
        0.85,
        -1.26,
        "snorkel",
        ha="center",
        va="top",
        fontsize=8.8,
        fontweight="bold",
        color=LEADER,
    )
    # Dashed amber snorkel TM helix crossing back to extracellular face
    ax5.add_patch(
        FancyBboxPatch(
            (snorkel_x - 0.14, -0.78),
            0.28,
            1.56,
            boxstyle="round,pad=0.03,rounding_size=0.13",
            facecolor="white",
            edgecolor=LEADER,
            linewidth=1.5,
            linestyle="--",
            zorder=4,
        )
    )
    ax5.plot([snorkel_x, snorkel_x], [0.78, 1.20], color=LEADER, lw=2.0, ls="--", zorder=3)
    draw_cassette(ax5, snorkel_x, 1.40, w=0.88, h=0.40)
    ax5.text(
        snorkel_x,
        1.70,
        "or C-snorkel",
        ha="center",
        va="bottom",
        fontsize=8.6,
        fontweight="semibold",
        color=LEADER,
    )

    # 6. Built CDS breakdown barplot (matches placement table: n = 2,736 built CDSs)
    _draw_breakdown_barplot(ax6, c)

    # Legend strip at bottom
    fig.text(
        0.5,
        0.015,
        f"First matching rule assigns each built CDS (DeepTMHMM v1 on exact built sequence, plus {c['overrides']} structural/experimental overrides).\n"
        "Teal box = 51-aa SpyTag003–ALFA tag;  dashed box = cleaved SP / Igκ leader;  dashed amber helix = optional C-terminal snorkel.",
        ha="center",
        va="bottom",
        fontsize=9.6,
        color=GREY,
        linespacing=1.35,
    )
    fig.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.12)
    # Give panel 6 breathing room on its left for y-axis labels and align header with Panels 4-5
    pos6 = ax6.get_position()
    ax6.set_position([pos6.x0 + 0.060, pos6.y0 + 0.040, pos6.width - 0.060, pos6.height - 0.11])
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    save_figure(fig, OUT_DIR / BASENAME)
    plt.close(fig)
    print(f"wrote {OUT_DIR / (BASENAME + '.png')} ({c})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
