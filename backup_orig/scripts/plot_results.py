#!/usr/bin/env python3
"""
plot_results.py — Generate publication-quality figures from DSDE results.

Figures produced:
  1. scaling.pdf     — Time vs P (all algos), fixed k=4, m=64, d=0
  2. kswitch.pdf     — Time vs k (NBX vs PCX), fixed P=16, m=64, d=0
  3. msgsize.pdf     — Time vs msg_size (NBX vs PCX), fixed P=16, k=4, d=0
  4. irregularity.pdf— Time vs d (NBX vs PCX), fixed P=16, k=4, m=64

Usage:
    python3 plot_results.py <results/raw/> [output_dir]
"""

import sys
import os
import csv
import math
import glob
import statistics
from collections import defaultdict

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
except ImportError:
    print("matplotlib not available — install with: pip install matplotlib")
    sys.exit(1)

COLORS = {"NBX": "#1f77b4", "PCX": "#ff7f0e",
          "PEX": "#2ca02c", "RSX": "#d62728"}
MARKERS= {"NBX": "o",       "PCX": "s",
          "PEX": "^",       "RSX": "D"}

def load(raw_dir):
    rows = []
    for path in glob.glob(os.path.join(raw_dir, "*.csv")):
        with open(path) as f:
            reader = csv.DictReader(f)
            for row in reader:
                try:
                    rows.append({
                        "algo":     row["algo"],
                        "P":        int(row["P"]),
                        "k":        int(row["k"]),
                        "msg_size": int(row["msg_size"]),
                        "d":        float(row["d"]),
                        "time_sec": float(row["time_sec"]),
                    })
                except (KeyError, ValueError):
                    continue
    return rows

def group_median(rows, x_key, x_vals, algo_list, filters):
    """Return dict: algo -> (x_vals, medians_us)"""
    result = {}
    for algo in algo_list:
        xs, ys = [], []
        for xv in x_vals:
            subset = [r["time_sec"] for r in rows
                      if r["algo"] == algo
                      and r[x_key] == xv
                      and all(r[k] == v for k, v in filters.items())]
            if subset:
                xs.append(xv)
                ys.append(statistics.median(subset) * 1e6)
        result[algo] = (xs, ys)
    return result

def save_fig(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, name)
    fig.savefig(path, bbox_inches="tight", dpi=150)
    print(f"  Saved {path}")

def plot_scaling(rows, outdir):
    fig, ax = plt.subplots(figsize=(6, 4))
    P_vals = sorted({r["P"] for r in rows})
    data = group_median(rows, "P", P_vals, list(COLORS.keys()),
                        {"k": 4, "msg_size": 64, "d": 0.0})
    for algo, (xs, ys) in data.items():
        if xs:
            ax.semilogy(xs, ys, marker=MARKERS[algo],
                        color=COLORS[algo], label=algo)
    # reference lines
    if P_vals:
        pmin, pmax = P_vals[0], P_vals[-1]
        ax.semilogy([pmin, pmax],
                    [ys[0] if data["PEX"][0] else 1,
                     ys[0] * pmax/pmin if data["PEX"][0] else pmax],
                    "k--", lw=0.8, label="O(P) ref")
        log_ref_y0 = data["NBX"][1][0] if data["NBX"][1] else 1
        ax.semilogy([pmin, pmax],
                    [log_ref_y0,
                     log_ref_y0 * math.log2(pmax)/math.log2(max(pmin,2))],
                    "k:", lw=0.8, label="O(log P) ref")
    ax.set_xlabel("Number of processes (P)")
    ax.set_ylabel("Time (µs, log scale)")
    ax.set_title("DSDE Scaling: Time vs P\n(k=4, m=64 B, d=0 uniform)")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    save_fig(fig, outdir, "scaling.pdf")
    plt.close(fig)

def plot_kswitch(rows, outdir):
    fig, ax = plt.subplots(figsize=(6, 4))
    k_vals = sorted({r["k"] for r in rows})
    data = group_median(rows, "k", k_vals, ["NBX", "PCX"],
                        {"P": 16, "msg_size": 64, "d": 0.0})
    for algo, (xs, ys) in data.items():
        if xs:
            ax.plot(xs, ys, marker=MARKERS[algo],
                    color=COLORS[algo], label=algo)
    ax.set_xlabel("Neighbourhood size (k)")
    ax.set_ylabel("Time (µs)")
    ax.set_title("DSDE Switching Point: Time vs k\n(P=16, m=64 B, d=0)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    save_fig(fig, outdir, "kswitch.pdf")
    plt.close(fig)

def plot_msgsize(rows, outdir):
    fig, ax = plt.subplots(figsize=(6, 4))
    m_vals = sorted({r["msg_size"] for r in rows})
    data = group_median(rows, "msg_size", m_vals, ["NBX", "PCX"],
                        {"P": 16, "k": 4, "d": 0.0})
    for algo, (xs, ys) in data.items():
        if xs:
            ax.semilogx(xs, ys, marker=MARKERS[algo],
                        color=COLORS[algo], label=algo, base=2)
    ax.set_xlabel("Message size (bytes, log₂ scale)")
    ax.set_ylabel("Time (µs)")
    ax.set_title("DSDE vs Message Size\n(P=16, k=4, d=0)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    save_fig(fig, outdir, "msgsize.pdf")
    plt.close(fig)

def plot_irregularity(rows, outdir):
    fig, ax = plt.subplots(figsize=(6, 4))
    d_vals = sorted({r["d"] for r in rows})
    data = group_median(rows, "d", d_vals, ["NBX", "PCX"],
                        {"P": 16, "k": 4, "msg_size": 64})
    for algo, (xs, ys) in data.items():
        if xs:
            ax.plot(xs, ys, marker=MARKERS[algo],
                    color=COLORS[algo], label=algo)
    ax.set_xlabel("Irregularity parameter (d)\n0=uniform, higher=more skewed")
    ax.set_ylabel("Time (µs)")
    ax.set_title("DSDE vs Communication Irregularity\n(P=16, k=4, m=64 B)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    save_fig(fig, outdir, "irregularity.pdf")
    plt.close(fig)

def main():
    if len(sys.argv) < 2:
        print("Usage: plot_results.py <raw_dir> [output_dir]")
        sys.exit(1)
    raw_dir  = sys.argv[1]
    out_dir  = sys.argv[2] if len(sys.argv) > 2 else "plots"
    rows = load(raw_dir)
    if not rows:
        print("No data found."); sys.exit(1)
    print(f"Loaded {len(rows)} data points.")
    plot_scaling(rows, out_dir)
    plot_kswitch(rows, out_dir)
    plot_msgsize(rows, out_dir)
    plot_irregularity(rows, out_dir)
    print("Done.")

if __name__ == "__main__":
    main()
