#!/usr/bin/env python3
"""Figures for the corrected paper, drawn at their printed size (readability fix; data unchanged).

Same inputs and statistics as scripts/make_figures_v4.py (median; percentile bootstrap CI of the
median, B=2000, seed 1; skew ratio CI from independent bootstraps). Only the figure geometry and font
sizes differ, so that text is printed at about 6.5-8 pt without scaling.

Inputs (read-only):
  results/wsl_openmpi/reproduction/raw/repro_P{P}_k6_m512_d0.0.csv     P = 8, 16, 32, 64
  results/wsl_openmpi/extension/raw/ext_P32_k2_m{m}_d{d}.csv           k = 2
  results/wsl_openmpi_extension_k6_12/raw/ext_P32_k{k}_m{m}_d{d}.csv   k = 6, 12 (feasible configurations)

Outputs (new files only, in paper/figures_v5/):
  fig1_reproduction_v5.pdf / .png
  fig2_extension_v5.pdf / .png
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

PROJ = r"c:\college\sem5\nhpc\nhpc_project"
OUTDIR = os.path.join(PROJ, "paper", "figures_v5")
ALGOS = ["PEX", "PCX", "RSX", "NBX"]
COL = {"PEX": "#1f77b4", "PCX": "#ff7f0e", "RSX": "#2ca02c", "NBX": "#d62728"}
MK = {"PEX": "o", "PCX": "s", "RSX": "^", "NBX": "D"}
B = 2000
SEED = 1


def read_raw(path, expect_rounds):
    arr = {a: {} for a in ALGOS}
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row or row[0] == "algo":
                continue
            arr[row[0].strip()][int(row[5])] = float(row[6]) * 1e6
    out = {}
    for a in ALGOS:
        if sorted(arr[a]) != list(range(expect_rounds)):
            raise SystemExit(f"{path}: {a} rounds incomplete")
        out[a] = np.array([arr[a][r] for r in range(expect_rounds)])
    return out


def ci(values):
    rng = np.random.default_rng(SEED)
    n = values.size
    idx = rng.integers(0, n, size=(B, n))
    meds = np.sort(np.median(values[idx], axis=1))
    return float(meds[int(0.025 * B)]), float(meds[min(B - 1, int(0.975 * B))])


def ratio_ci(num, den):
    rng = np.random.default_rng(SEED)
    rn = np.median(num[rng.integers(0, num.size, (B, num.size))], axis=1)
    rd = np.median(den[rng.integers(0, den.size, (B, den.size))], axis=1)
    rs = np.sort(rn / rd)
    return float(np.median(num) / np.median(den)), float(rs[int(0.025 * B)]), float(rs[min(B - 1, int(0.975 * B))])


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Serif", "axes.linewidth": 0.6})

    # ---- Figure 1: reproduction ----
    Ps = [8, 16, 32, 64]
    repro = {P: read_raw(os.path.join(PROJ, "results", "wsl_openmpi", "reproduction", "raw",
                                      f"repro_P{P}_k6_m512_d0.0.csv"), 1000) for P in Ps}
    fig1, ax = plt.subplots(figsize=(2.9, 1.55), dpi=300)
    for a in ALGOS:
        med = np.array([np.median(repro[P][a]) for P in Ps])
        lo = np.array([ci(repro[P][a])[0] for P in Ps])
        hi = np.array([ci(repro[P][a])[1] for P in Ps])
        ax.errorbar(Ps, med, yerr=[med - lo, hi - med], color=COL[a], marker=MK[a], ms=3, lw=0.9,
                    capsize=1.8, elinewidth=0.6, label=a)
    ax.set_xscale("log", base=2)
    ax.set_xticks(Ps)
    ax.set_xticklabels([str(P) for P in Ps])
    ax.set_xlabel("processes P (all oversubscribed)", fontsize=7.5)
    ax.set_ylabel("median time per round (µs)", fontsize=7.5)
    ax.tick_params(labelsize=7, length=2, width=0.5)
    ax.legend(fontsize=6.5, frameon=False, ncol=2, handlelength=1.6, columnspacing=0.8)
    ax.grid(alpha=0.3, lw=0.4)
    fig1.tight_layout(pad=0.3)
    fig1.savefig(os.path.join(OUTDIR, "fig1_reproduction_v5.pdf"))
    fig1.savefig(os.path.join(OUTDIR, "fig1_reproduction_v5.png"))
    plt.close(fig1)

    # ---- Figure 2: extension ----
    MS = [64, 4096, 262144]
    ext = {}

    def load_ext(k, m, d):
        if k == 2:
            p = os.path.join(PROJ, "results", "wsl_openmpi", "extension", "raw", f"ext_P32_k2_m{m}_d{d:.1f}.csv")
        else:
            p = os.path.join(PROJ, "results", "wsl_openmpi_extension_k6_12", "raw", f"ext_P32_k{k}_m{m}_d{d:.1f}.csv")
        return read_raw(p, 200)

    valid = [(2, d) for d in (0.0, 0.5, 1.0)] + [(6, 0.0), (6, 0.5)] + [(12, 0.0)]
    for k, d in valid:
        for m in MS:
            ext[(k, m, d)] = load_ext(k, m, d)

    fig2, axes = plt.subplots(1, 2, figsize=(6.3, 1.6), dpi=300, gridspec_kw={"width_ratios": [1.1, 1.0]})
    ax = axes[0]
    ks = [2, 6, 12]
    msz_lab = {64: "64 B", 4096: "4 KiB", 262144: "256 KiB"}
    lsty = {64: ":", 4096: "--", 262144: "-"}
    for m in MS:
        for a in ALGOS:
            med = [np.median(ext[(k, m, 0.0)][a]) for k in ks]
            ax.plot(ks, med, color=COL[a], ls=lsty[m], marker=MK[a], ms=2.6, lw=0.9)
    handles = [Line2D([], [], color=COL[a], marker=MK[a], ms=2.6, lw=0.9, label=a) for a in ALGOS]
    handles += [Line2D([], [], color="k", ls=lsty[m], lw=0.9, label=msz_lab[m]) for m in MS]
    ax.legend(handles=handles, fontsize=5.8, frameon=False, ncol=2, handlelength=1.8, columnspacing=0.8)
    ax.set_yscale("log")
    ax.set_xticks(ks)
    ax.set_xlabel("mean out-degree k (d = 0)", fontsize=7.5)
    ax.set_ylabel("median time per round (µs)", fontsize=7.5)
    ax.tick_params(labelsize=7, length=2, width=0.5)
    ax.grid(alpha=0.3, lw=0.4)
    ax.set_title("(a) density", fontsize=7.5)

    ax = axes[1]
    combos = [(2, 0.5), (2, 1.0), (6, 0.5)]
    width = 0.2
    for ci_i, m in enumerate(MS):
        for j, (k, d) in enumerate(combos):
            for ai, a in enumerate(ALGOS):
                r, lo, hi = ratio_ci(ext[(k, m, d)][a], ext[(k, m, 0.0)][a])
                x = ci_i * (len(combos) + 1) + j + (ai - 1.5) * width
                ax.bar(x, r, width=width, color=COL[a], edgecolor="none")
                ax.errorbar(x, r, yerr=[[r - lo], [hi - r]], color="k", lw=0.5, capsize=0.8)
    ax.axhline(1.0, color="k", lw=0.6, ls="--")
    centres = [ci_i * (len(combos) + 1) + (len(combos) - 1) / 2 for ci_i in range(len(MS))]
    ax.set_xticks(centres)
    ax.set_xticklabels([msz_lab[m] for m in MS], fontsize=7)
    ax.set_ylabel("median ratio, d vs d=0", fontsize=7.5)
    ax.tick_params(labelsize=7, length=2, width=0.5)
    ax.grid(alpha=0.3, lw=0.4, axis="y")
    ax.set_title("(b) skew ratio; bars: k=2 d=0.5, k=2 d=1.0, k=6 d=0.5", fontsize=6.8)
    fig2.tight_layout(pad=0.3)
    fig2.savefig(os.path.join(OUTDIR, "fig2_extension_v5.pdf"))
    fig2.savefig(os.path.join(OUTDIR, "fig2_extension_v5.png"))
    plt.close(fig2)
    print("wrote", OUTDIR)


if __name__ == "__main__":
    main()
