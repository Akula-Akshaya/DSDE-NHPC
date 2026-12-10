#!/usr/bin/env python3
"""Figures and the paper's number table, generated directly from the raw benchmark CSVs.

Inputs (read-only):
  results/wsl_openmpi/reproduction/raw/repro_P{P}_k6_m512_d0.0.csv     P = 8, 16, 32, 64
  results/wsl_openmpi/extension/raw/ext_P32_k2_m{m}_d{d}.csv           k = 2 (9 configurations)
  results/wsl_openmpi_extension_k6_12/raw/ext_P32_k{k}_m{m}_d{d}.csv   k = 6, 12 (9 valid configurations)

Outputs (new files only, in paper/figures_v4/):
  fig1_reproduction_v4.pdf / .png     median time vs P, 95% bootstrap CI of the median
  fig2_extension_v4.pdf / .png        left: median vs k at d=0; right: skew ratio (d/d=0) with 95% CI
  numbers_v4.csv                      every number quoted in the paper, computed here

Statistics: median; bootstrap 95% CI of the median (percentile, B=2000, seed 1; index rule as in
scripts/analyse_v2.py). The CIs express within-block sampling uncertainty only.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

PROJ = r"c:\college\sem5\nhpc\nhpc_project"
OUTDIR = os.path.join(PROJ, "paper", "figures_v4")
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
    numbers = []  # rows: figure, item, value, lo, hi, unit, source

    # ---- Figure 1: reproduction ----
    Ps = [8, 16, 32, 64]
    repro = {}
    for P in Ps:
        p = os.path.join(PROJ, "results", "wsl_openmpi", "reproduction", "raw", f"repro_P{P}_k6_m512_d0.0.csv")
        arr = read_raw(p, 1000)
        repro[P] = arr
        for a in ALGOS:
            med = float(np.median(arr[a]))
            lo, hi = ci(arr[a])
            numbers.append(["fig1", f"P={P} {a} median", f"{med:.1f}", f"{lo:.1f}", f"{hi:.1f}", "us", os.path.basename(p)])

    fig1, ax = plt.subplots(figsize=(3.4, 2.5), dpi=200)
    for a in ALGOS:
        med = [np.median(repro[P][a]) for P in Ps]
        lo = [ci(repro[P][a])[0] for P in Ps]
        hi = [ci(repro[P][a])[1] for P in Ps]
        yerr = [np.array(med) - np.array(lo), np.array(hi) - np.array(med)]
        ax.errorbar(Ps, med, yerr=yerr, color=COL[a], marker=MK[a], ms=3.5, lw=1, capsize=2, label=a)
    ax.set_xscale("log", base=2)
    ax.set_xticks(Ps)
    ax.set_xticklabels([str(P) for P in Ps])
    ax.set_xlabel("processes P (all oversubscribed)", fontsize=7)
    ax.set_ylabel("median time per round (µs)", fontsize=7)
    ax.tick_params(labelsize=6)
    ax.legend(fontsize=6, frameon=False, ncol=2)
    ax.grid(alpha=0.3, lw=0.4)
    fig1.tight_layout()
    fig1.savefig(os.path.join(OUTDIR, "fig1_reproduction_v4.pdf"))
    fig1.savefig(os.path.join(OUTDIR, "fig1_reproduction_v4.png"))
    plt.close(fig1)

    # ---- Figure 2: extension ----
    MS = [64, 4096, 262144]
    ext = {}
    def load_ext(k, m, d):
        if k == 2:
            p = os.path.join(PROJ, "results", "wsl_openmpi", "extension", "raw", f"ext_P32_k2_m{m}_d{d:.1f}.csv")
        else:
            p = os.path.join(PROJ, "results", "wsl_openmpi_extension_k6_12", "raw", f"ext_P32_k{k}_m{m}_d{d:.1f}.csv")
        return read_raw(p, 200), p

    valid = [(2, d) for d in (0.0, 0.5, 1.0)] + [(6, 0.0), (6, 0.5)] + [(12, 0.0)]
    for k, d in valid:
        for m in MS:
            arr, p = load_ext(k, m, d)
            ext[(k, m, d)] = arr
            for a in ALGOS:
                med = float(np.median(arr[a]))
                lo, hi = ci(arr[a])
                numbers.append(["fig2", f"k={k} m={m} d={d:.1f} {a} median", f"{med:.1f}", f"{lo:.1f}", f"{hi:.1f}", "us", os.path.basename(p)])

    fig2, axes = plt.subplots(1, 2, figsize=(7.0, 2.4), dpi=200, gridspec_kw={"width_ratios": [1.1, 1.0]})
    ax = axes[0]
    ks = [2, 6, 12]
    msz_lab = {64: "64 B", 4096: "4 KiB", 262144: "256 KiB"}
    lsty = {64: ":", 4096: "--", 262144: "-"}
    for m in MS:
        for a in ALGOS:
            med = [np.median(ext[(k, m, 0.0)][a]) for k in ks]
            ax.plot(ks, med, color=COL[a], ls=lsty[m], marker=MK[a], ms=2.5, lw=0.9)
    # legend proxies
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=COL[a], marker=MK[a], ms=3, lw=0.9, label=a) for a in ALGOS]
    handles += [Line2D([], [], color="k", ls=lsty[m], lw=0.9, label=msz_lab[m]) for m in MS]
    ax.legend(handles=handles, fontsize=5, frameon=False, ncol=2)
    ax.set_yscale("log")
    ax.set_xticks(ks)
    ax.set_xlabel("mean out-degree k (d = 0)", fontsize=7)
    ax.set_ylabel("median time per round (µs)", fontsize=7)
    ax.tick_params(labelsize=6)
    ax.grid(alpha=0.3, lw=0.4)
    ax.set_title("(a) density", fontsize=7)

    ax = axes[1]
    combos = [(2, 0.5), (2, 1.0), (6, 0.5)]
    xs = np.arange(len(combos) * len(MS))
    width = 0.2
    rows_ratio = []
    for ci_i, m in enumerate(MS):
        for j, (k, d) in enumerate(combos):
            for ai, a in enumerate(ALGOS):
                r, lo, hi = ratio_ci(ext[(k, m, d)][a], ext[(k, m, 0.0)][a])
                x = ci_i * (len(combos) + 1) + j + (ai - 1.5) * width
                ax.bar(x, r, width=width, color=COL[a], edgecolor="none")
                ax.errorbar(x, r, yerr=[[r - lo], [hi - r]], color="k", lw=0.5, capsize=0.8)
                rows_ratio.append([k, m, d, a, r, lo, hi])
                numbers.append(["fig2", f"skew ratio k={k} m={m} d={d:.1f}/d=0 {a}", f"{r:.3f}", f"{lo:.3f}", f"{hi:.3f}", "ratio", "ratio of medians; CI from independent bootstraps"])
    ax.axhline(1.0, color="k", lw=0.6, ls="--")
    centres = [ci_i * (len(combos) + 1) + (len(combos) - 1) / 2 for ci_i in range(len(MS))]
    ax.set_xticks(centres)
    ax.set_xticklabels([msz_lab[m] for m in MS], fontsize=6)
    ax.set_ylabel("median ratio, d vs d=0", fontsize=7)
    ax.tick_params(labelsize=6)
    ax.grid(alpha=0.3, lw=0.4, axis="y")
    ax.set_title("(b) skew sensitivity: bars k=2 d=0.5, k=2 d=1.0, k=6 d=0.5", fontsize=6)
    fig2.tight_layout()
    fig2.savefig(os.path.join(OUTDIR, "fig2_extension_v4.pdf"))
    fig2.savefig(os.path.join(OUTDIR, "fig2_extension_v4.png"))
    plt.close(fig2)

    with open(os.path.join(OUTDIR, "numbers_v4.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["figure", "item", "value", "ci_lo", "ci_hi", "unit", "source"])
        w.writerows(numbers)
    print(f"wrote figures and {len(numbers)} numbers to {OUTDIR}")


if __name__ == "__main__":
    main()
