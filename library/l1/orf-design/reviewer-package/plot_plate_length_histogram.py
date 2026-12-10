# ruff: noqa: RUF001
"""Insert-length histogram of the L1 order, colored by stock plate (brief section 10).

The order plan fills 96-well stock plates shortest-first by ordered insert length, so each
plate covers one contiguous length window. The dense middle of the distribution packs a
plate into a narrow window; the few long constructs in the tail are spread over a wide
window on the last plates, which is where subplate pooling error concentrates.

    uv run --locked python plot_plate_length_histogram.py [l1_order_plan.tsv]
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.cm import ScalarMappable
from matplotlib.colors import BoundaryNorm, ListedColormap

from deliverome_analysis.core.plotting import COLORS, save_figure, setup_plotting_style

HERE = Path(__file__).resolve().parent
DEFAULT_PLAN = HERE / "l1_order_plan.tsv"
FACTOR = (
    3.5  # fold titer drop per kb assumed by order_plan.py; used only to label within-plate spread
)
BIN_NT = 25


def main(plan_tsv: str | Path = DEFAULT_PLAN) -> None:
    plan = pd.read_csv(plan_tsv, sep="\t")
    plates = np.sort(plan["plate"].unique())
    n_plates = len(plates)
    assert len(plan) > 0 and n_plates >= 5
    last_plate = int(plates[-1])
    labelled_plates = (int(plates[0]), last_plate - 2, last_plate - 1, last_plate)
    bracketed_plates = tuple(int(p) for p in plates[-5:])
    # Plate number runs with length, so a ramp across brand hues keeps neighbours distinct
    # while the long-insert plates read as the warm end.
    ramp = sns.blend_palette(
        [COLORS["info"], COLORS["secondary"], "#7AAB9F", COLORS["accent"], COLORS["primary"]],
        n_colors=len(plates),
    )
    color = dict(zip(plates, ramp, strict=True))
    span = plan.groupby("plate")["insert_nt"].agg(["min", "max", "size"])
    span["nt"] = span["max"] - span["min"]

    setup_plotting_style()
    fig, (ax_a, ax_b) = plt.subplots(
        2, 1, figsize=(14, 10), gridspec_kw={"height_ratios": [1.1, 1]}, layout="constrained"
    )

    bins = np.arange(475, plan["insert_nt"].max() + BIN_NT, BIN_NT)
    ax_a.hist(
        [plan.loc[plan["plate"] == p, "insert_nt"] for p in plates],
        bins=bins,
        stacked=True,
        color=[color[p] for p in plates],
        linewidth=0,
    )
    # Dotted brackets mark each tail plate's length window above its bars.
    counts, _ = np.histogram(plan["insert_nt"], bins=bins)
    tail = span.loc[list(bracketed_plates)]
    in_tail = (bins[:-1] + BIN_NT > tail["min"].min()) & (bins[:-1] < tail["max"].max())
    y_bracket = counts[in_tail].max() + 12
    for p in bracketed_plates:
        # Adjacent plates share boundary lengths; a 12-nt inset keeps neighbouring brackets apart.
        lo, hi = span.at[p, "min"] + 12, span.at[p, "max"] - 12
        ax_a.plot(
            [lo, lo, hi, hi],
            [y_bracket - 8, y_bracket, y_bracket, y_bracket - 8],
            color=color[p],
            ls=":",
            lw=1.8,
            solid_capstyle="butt",
        )
        ax_a.text(
            (lo + hi) / 2,
            y_bracket + 2,
            f"P{p}",
            ha="center",
            va="bottom",
            fontsize="x-small",
            color=COLORS["dark"],
        )
    ax_a.set_xlabel("Ordered insert length (nt)")
    ax_a.set_ylabel(f"Constructs per {BIN_NT}-nt bin")
    ax_a.set_xlim(bins[0], bins[-1])
    cmap = ListedColormap(ramp)
    norm = BoundaryNorm(np.arange(0.5, len(plates) + 1.5), cmap.N)
    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax_a, pad=0.01, aspect=30)
    base_ticks = [1, *range(6, last_plate, 6)]
    if last_plate - base_ticks[-1] >= 3:
        base_ticks.append(last_plate)
    else:
        base_ticks[-1] = last_plate
    cbar.set_ticks(base_ticks)
    cbar.set_label("Stock plate (shortest first)")
    ax_a.text(-0.06, 1.02, "A", transform=ax_a.transAxes, fontweight="bold")

    rng = np.random.default_rng(0)
    for p in plates:
        y = plan.loc[plan["plate"] == p, "insert_nt"].to_numpy()
        x = p + rng.uniform(-0.28, 0.28, len(y))
        ax_b.scatter(x, y, s=6, color=color[p], alpha=0.7, linewidths=0, rasterized=True)
        ax_b.vlines(p, span.at[p, "min"], span.at[p, "max"], color=COLORS["dark"], lw=0.8, zorder=0)
    for p in labelled_plates:
        nt = span.at[p, "nt"]
        fold = FACTOR ** (nt / 1000)
        n = span.at[p, "size"]
        label = f"{nt} nt\n{fold:.1f}×" + (f"\n(n = {n})" if n != 96 else "")
        ax_b.annotate(
            label,
            (p, span.at[p, "max"]),
            xytext=(0, 6),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize="x-small",
        )
    last_n = int(span.at[last_plate, "size"])
    ax_b.set_xlim(0.2, len(plates) + 0.8)
    ax_b.set_ylim(top=plan["insert_nt"].max() + 900)
    x_ticks = sorted({1, *range(6, last_plate - 2, 6), last_plate - 1, last_plate})
    ax_b.set_xticks(x_ticks)
    ax_b.set_xlabel(f"Stock plate (96 wells; Plate {last_plate} holds {last_n})")
    ax_b.set_ylabel("Ordered insert length (nt)")
    ax_b.text(-0.06, 1.02, "B", transform=ax_b.transAxes, fontweight="bold")

    save_figure(fig, "l1_insert_length_by_plate", output_dir=HERE / "figures")

    print(span.to_string())
    bulk = span.loc[2 : last_plate - 2, "nt"]
    print(
        f"Plates 2-{last_plate - 2} window: median {bulk.median():.0f} nt, max {bulk.max()} nt (plate {bulk.idxmax()})"
    )
    for p in labelled_plates:
        print(
            f"Plate {p}: {span.at[p, 'nt']} nt, {FACTOR ** (span.at[p, 'nt'] / 1000):.2f}x molar weight spread"
        )


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_PLAN)
