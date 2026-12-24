#!/usr/bin/env python3
"""Figures for the aging-clock results.

Reads what run.py already wrote in results/ and draws two PNGs:
  results/figures/shared-genes.png   percent change per decade for the genes that
                                     move the same way in all three tissues
  results/figures/gene-counts.png    how many genes pass FDR 0.05 in each tissue

Nothing here recomputes statistics; it only plots the CSVs. Association with age
is not causation, and the figures are labeled that way.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
OUT = RESULTS / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Validated diverging pair (blue <-> red) with a gray neutral.
UP, DOWN, GRID, TEXT, MUTED = "#e02b1d", "#257de0", "#e6e6e6", "#191919", "#666666"
TISSUES = ["artery_tibial", "liver", "muscle_skeletal"]
LABELS = {"artery_tibial": "Artery (tibial)", "liver": "Liver", "muscle_skeletal": "Skeletal muscle"}


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=MUTED, length=0, labelsize=9)


def shared_genes(per_direction=10):
    """Top risers and top fallers, so the figure shows both directions rather than
    the strongest effects, which are all upward."""
    data = rows(RESULTS / "age-genes-shared.csv")
    data = [r for r in data if r["same_direction"] == "True"]
    data.sort(key=lambda r: float(r["mean_change_per_decade_pct"]))
    data = data[:per_direction] + data[-per_direction:]
    names = [r["Description"] for r in data]
    vals = [float(r["mean_change_per_decade_pct"]) for r in data]

    fig, ax = plt.subplots(figsize=(7.2, 0.33 * len(names) + 1.6), dpi=200)
    bars = ax.barh(names, vals, height=0.62,
                   color=[UP if v > 0 else DOWN for v in vals])
    for bar in bars:
        bar.set_joinstyle("round")
    ax.axvline(0, color=MUTED, lw=1)
    pad = max(abs(v) for v in vals) * 0.06
    for name, v in zip(names, vals):
        ax.text(v + (pad if v > 0 else -pad), name, f"{v:+.1f}%",
                va="center", ha="left" if v > 0 else "right", fontsize=8, color=TEXT)
    # Room for the value label outside each bar end, on both sides.
    lo, hi = min(vals), max(vals)
    margin = (hi - lo) * 0.14
    ax.set_xlim(lo - margin, hi + margin)
    ax.set_xlabel("change per decade of age (%)", fontsize=9, color=MUTED)
    ax.set_title("The genes that rise and fall most with age in all three tissues",
                 fontsize=12, color=TEXT, loc="left", pad=14)
    ax.xaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    style(ax)
    handles = [plt.Rectangle((0, 0), 1, 1, color=UP), plt.Rectangle((0, 0), 1, 1, color=DOWN)]
    ax.legend(handles, ["higher with age", "lower with age"], frameon=False, fontsize=8,
              labelcolor=MUTED, loc="lower right", bbox_to_anchor=(1.0, -0.02))
    fig.text(0.01, 0.005, "GTEx v10, age-associated expression. Association, not cause.",
             fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(OUT / "shared-genes.png", facecolor="white")
    plt.close(fig)
    return len(data)


def gene_counts(alpha=0.05):
    counts, ups = [], []
    for t in TISSUES:
        data = rows(RESULTS / f"age-genes-{t}.csv")
        sig = [r for r in data if float(r["fdr"]) < alpha]
        counts.append(len(sig))
        ups.append(sum(1 for r in sig if float(r["slope_per_year"]) > 0))

    fig, ax = plt.subplots(figsize=(6.4, 3.4), dpi=200)
    names = [LABELS[t] for t in TISSUES]
    bars = ax.bar(names, counts, width=0.52, color=DOWN)
    for bar in bars:
        bar.set_joinstyle("round")
    for x, (n, up) in enumerate(zip(counts, ups)):
        split = f"{up:,} up, {n - up:,} down"
        if n < max(counts) * 0.15:  # a short bar has no room inside it
            ax.text(x, n + max(counts) * 0.02, f"{n:,}  ({split})", ha="center",
                    fontsize=9.5, color=TEXT)
        else:
            ax.text(x, n + max(counts) * 0.02, f"{n:,}", ha="center", fontsize=10, color=TEXT)
            ax.text(x, n * 0.5, split.replace(", ", "\n"), ha="center", va="center",
                    fontsize=8.5, color="white")
    ax.set_ylim(0, max(counts) * 1.14)
    ax.set_ylabel(f"genes passing FDR {alpha}", fontsize=9, color=MUTED)
    ax.set_title("Age-associated genes found in each tissue", fontsize=12, color=TEXT,
                 loc="left", pad=14)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MultipleLocator(max(1, round(max(counts) / 4, -2) or 1)))
    style(ax)
    fig.text(0.01, 0.01, "GTEx v10, donor-level model with expression PCs as covariates.",
             fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUT / "gene-counts.png", facecolor="white")
    plt.close(fig)
    return counts


if __name__ == "__main__":
    n = shared_genes()
    counts = gene_counts()
    print(f"results/figures/shared-genes.png  {n} shared genes plotted")
    print(f"results/figures/gene-counts.png   {dict(zip(TISSUES, counts))}")
