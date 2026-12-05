"""Figure: MS shares against FLD shares before and after cleaning, six runs.

Panels A-F: one run each. Each point is one FLD peak; x = FLD share, y = MS share, open
orange = protonated ions only, filled blue = all ions assigned to the species. The dashed line
is y = x. Axes use a square-root scale so small and large peaks are both readable.
Panel G: TV(protonated) - TV(all assigned) with 95% bootstrap intervals over FLD peaks
(2000 resamples, seed 0, as in census_run.py); positive = cleaning moves MS toward FLD.
Shuffle p: the signal cleaning added to each peak is shuffled across peaks (5000 shuffles,
seed 0, as in census_run.py), from raw intensities (fld_area, ms_protonated, ms_all).

Inputs are the fld_validation.tsv tables written by census_run.py.
Usage: python scripts/fig_fld_validation.py <out_prefix>
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from glyverity.validate import bootstrap_tv_difference, permutation_test, total_variation

HERE = Path(__file__).resolve().parents[1] / "data" / "results" / "fld_validation"
RUNS = [
    ("fetuin_2ab.tsv", "Fetuin, 2-AB", "Agilent Q-TOF, lab 1"),
    ("ifnb_2ab.tsv", "IFN-β, 2-AB", "Orbitrap Fusion, lab 2"),
    ("ifnb_proa_a.tsv", "IFN-β, ProA (a)", "Orbitrap Fusion, lab 2"),
    ("ifnb_proa_b.tsv", "IFN-β, ProA (b)", "Orbitrap Fusion, lab 2"),
    ("igg_rfms_ctr.tsv", "IgG, RFMS (control)", "Orbitrap Exploris 120, lab 3"),
    ("igg_rfms_ring14.tsv", "IgG, RFMS (Ring14)", "Orbitrap Exploris 120, lab 3"),
]
BLUE, ORANGE = "#2a78d6", "#eb6834"  # validated pair (dataviz validator, light surface)
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def load(name: str) -> dict[str, np.ndarray]:
    with open(HERE / name, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    d = {k: np.array([float(r[k]) for r in rows]) for k in ("fld_area", "ms_protonated", "ms_all")}
    # shares from the raw areas (6 significant figures) rather than the 4-decimal share columns
    d["fld_share"] = d["fld_area"] / d["fld_area"].sum()
    d["ms_protonated_share"] = d["ms_protonated"] / d["ms_protonated"].sum()
    d["ms_all_share"] = d["ms_all"] / d["ms_all"].sum()
    return d


def main() -> int:
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "fig_fld_validation")
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
        "ytick.color": INK2, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42,
        "svg.fonttype": "none",
    })
    fig = plt.figure(figsize=(7.0, 7.6))  # two-column width
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.7], hspace=1.0, wspace=0.42)
    stats = []
    for i, (fn, title, sub) in enumerate(RUNS):
        d = load(fn)
        ax = fig.add_subplot(gs[i // 3, i % 3])
        lim = 0.38
        ax.plot([0, lim], [0, lim], ls=(0, (3, 2)), lw=0.7, color=INK2, zorder=1)
        ax.scatter(d["fld_share"], d["ms_protonated_share"], s=14, facecolors="none",
                   edgecolors=ORANGE, linewidths=0.8, zorder=3, label="Protonated ions")
        ax.scatter(d["fld_share"], d["ms_all_share"], s=14, color=BLUE, edgecolors="#fcfcfb",
                   linewidths=0.5, zorder=4, label="All assigned ions")
        for a in (ax.set_xscale, ax.set_yscale):
            a("function", functions=(np.sqrt, np.square))
        ticks = [0, 0.01, 0.05, 0.1, 0.2, 0.3]
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.set_xticklabels(["0", ".01", ".05", ".1", ".2", ".3"])
        ax.set_yticklabels(["0", ".01", ".05", ".1", ".2", ".3"])
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.set_aspect("equal")
        ax.grid(color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        n = len(d["fld_share"])
        tv_p = total_variation(d["ms_protonated_share"], d["fld_share"])
        tv_a = total_variation(d["ms_all_share"], d["fld_share"])
        ax.set_title(f"{title}\n{sub}\n{n} FLD peaks\nTV {tv_p:.3f} \u2192 {tv_a:.3f}",
                     fontsize=6.5, color=INK, loc="left", pad=4, linespacing=1.3)
        ax.set_xlabel("FLD share")
        if i % 3 == 0:
            ax.set_ylabel("MS share")
        n = len(d["fld_share"])
        tv_p = total_variation(d["ms_protonated_share"], d["fld_share"])
        tv_a = total_variation(d["ms_all_share"], d["fld_share"])
        ax.text(-0.02, 1.47, "ABCDEF"[i], transform=ax.transAxes, fontsize=9,
                fontweight="bold", color=INK, va="bottom")
        diff, lo, hi = bootstrap_tv_difference(d["ms_protonated_share"], d["ms_all_share"],
                                               d["fld_share"])
        _, _, pval = permutation_test(d["ms_protonated"], d["ms_all"] - d["ms_protonated"],
                                      d["fld_area"])
        stats.append((title, n, diff, lo, hi, pval))
        if i == 0:
            handles, labels = ax.get_legend_handles_labels()

    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.035), ncol=2,
               frameon=False, fontsize=7, handletextpad=0.3, columnspacing=1.5)
    ax = fig.add_subplot(gs[2, :2])
    y = np.arange(len(stats))[::-1]
    for yy, (title, n, diff, lo, hi, pval) in zip(y, stats):
        ax.plot([lo, hi], [yy, yy], color=BLUE, lw=2, solid_capstyle="round")
        ax.scatter([diff], [yy], s=28, color=BLUE, edgecolors="#fcfcfb", linewidths=0.8,
                   zorder=3)
        ptxt = "p < 0.001" if pval < 0.001 else f"p = {pval:.3f}"
        lab = f"{diff:+.3f}  [{lo:+.3f}, {hi:+.3f}]   shuffle {ptxt}".replace("-", "\u2212")
        ax.text(1.02, yy, lab,
                va="center", fontsize=6, color=INK2,
                transform=mpl.transforms.blended_transform_factory(ax.transAxes, ax.transData))
    ax.axvline(0, color=INK2, lw=0.7, ls=(0, (3, 2)))
    ax.set_yticks(y)
    ax.set_yticklabels([f"{t} (n = {n})" for t, n, *_ in stats])
    ax.set_xlim(-0.15, 0.22)
    ax.set_xlabel("TV(protonated) − TV(all assigned), 95% bootstrap interval")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.text(-0.02, 1.02, "G", transform=ax.transAxes, fontsize=9, fontweight="bold",
            color=INK, ha="right")
    top = len(stats) - 0.35
    ax.text(-0.006, top, "\u2190 away from FLD", fontsize=6, color=INK2, ha="right", va="bottom")
    ax.text(0.006, top, "toward FLD \u2192", fontsize=6, color=INK2, ha="left", va="bottom")
    ax.set_ylim(-0.5, len(stats) - 0.05)

    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{out}.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight",
                    facecolor="white")
    for title, n, diff, lo, hi, pval in stats:
        print(f"{title:<22} n={n:3d}  diff {diff:+.3f}  [{lo:+.3f}, {hi:+.3f}]  shuffle p {pval:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
