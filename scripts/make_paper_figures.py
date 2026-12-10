#!/usr/bin/env python3
"""
make_paper_figures.py -- single-column figures for the two-page paper.

Reads the statistics written by plot_results.py (never raw data) and writes:
  fig_reproduction.png  median time per round vs P (error bars: 95% bootstrap CI of the median)
  fig_skew_ratio.png    ratio of median time at d=1.0 to d=0.0, per protocol and message size
                        (ratio of medians; the CI of the ratio was not computed)

Usage:
  python make_paper_figures.py <analysis_dir> <out_dir>
"""
import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ALGOS = ["PEX", "PCX", "RSX", "NBX"]
COLORS = {"PEX": "#2ca02c", "PCX": "#ff7f0e", "RSX": "#d62728", "NBX": "#1f77b4"}
MARKERS = {"PEX": "^", "PCX": "s", "RSX": "D", "NBX": "o"}
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
                     "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5})


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fig_reproduction(analysis_dir, out_dir):
    rows = read(os.path.join(analysis_dir, "reproduction", "stats.csv"))
    fig, ax = plt.subplots(figsize=(3.4, 2.35))
    for a in ALGOS:
        pts = sorted((int(r["P"]), r) for r in rows if r["algo"] == a)
        xs = [p for p, _ in pts]
        ys = [float(r["median_us"]) for _, r in pts]
        lo = [float(r["median_us"]) - float(r["median_ci95_lo_us"]) for _, r in pts]
        hi = [float(r["median_ci95_hi_us"]) - float(r["median_us"]) for _, r in pts]
        ax.errorbar(xs, ys, yerr=[lo, hi], marker=MARKERS[a], color=COLORS[a], label=a,
                    capsize=1.5, lw=0.9, ms=3.5)
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks([8, 16, 32, 64])
    ax.set_xticklabels(["8", "16", "32", "64"])
    ax.set_xlabel("Processes P (all oversubscribed)")
    ax.set_ylabel("Median time per round (µs)")
    ax.grid(True, which="major", alpha=0.3, lw=0.5)
    ax.legend(ncol=4, loc="upper left", frameon=False, handlelength=1.5, columnspacing=0.8)
    fig.tight_layout(pad=0.3)
    path = os.path.join(out_dir, "fig_reproduction.png")
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print("wrote", path)


def fig_skew_ratio(analysis_dir, out_dir):
    rows = read(os.path.join(analysis_dir, "extension", "stats.csv"))
    med = {}
    for r in rows:
        med[(int(r["msg_size"]), float(r["d"]), r["algo"])] = float(r["median_us"])
    sizes = [64, 4096, 262144]
    labels = {64: "64 B", 4096: "4 KiB", 262144: "256 KiB"}
    shades = {64: "#9ecae1", 4096: "#4292c6", 262144: "#08306b"}
    fig, ax = plt.subplots(figsize=(3.4, 2.1))
    width = 0.25
    for j, m in enumerate(sizes):
        vals = [med[(m, 1.0, a)] / med[(m, 0.0, a)] for a in ALGOS]
        xs = [i + (j - 1) * width for i in range(len(ALGOS))]
        ax.bar(xs, vals, width=width, color=shades[m], label=labels[m])
        for x, v in zip(xs, vals):
            ax.text(x, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=5.2, rotation=90)
    ax.axhline(1.0, color="black", lw=0.6, ls="--")
    ax.set_xticks(range(len(ALGOS)))
    ax.set_xticklabels(ALGOS)
    ax.set_ylabel("Median time, d=1.0 / d=0.0")
    ax.set_ylim(0, 4.6)
    ax.grid(True, axis="y", alpha=0.3, lw=0.5)
    ax.legend(ncol=3, loc="upper left", frameon=False, handlelength=1.0, columnspacing=0.8)
    fig.tight_layout(pad=0.3)
    path = os.path.join(out_dir, "fig_skew_ratio.png")
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print("wrote", path)


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    analysis_dir, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    fig_reproduction(analysis_dir, out_dir)
    fig_skew_ratio(analysis_dir, out_dir)


if __name__ == "__main__":
    main()
