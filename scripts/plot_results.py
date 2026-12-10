#!/usr/bin/env python3
"""
plot_results.py -- statistics and figures for the DSDE reproduction and extension.

Usage (run on the cluster, on the raw output of ONE sweep):
    python3 plot_results.py <raw_dir> <out_dir> --sweep reproduction
    python3 plot_results.py <raw_dir> <out_dir> --sweep extension

The sweep name fixes the expected design. The script refuses to run (exit 1, with
the problems listed) if any expected configuration is missing, incomplete,
duplicated, or if rows from outside the design are present. Reproduction (k=6)
and extension (k=2) are separate sweeps and are never pooled.

Design (docs/research/reproduction_and_extension_design.md):
  reproduction: P in {8,16,32,64}, k=6, m=512 B, d=0.0, 1000 reps
  extension:    P=32, k=2, m in {64,4096,262144} B, d in {0.0,0.5,1.0}, 200 reps

Statistics:
  - Time per round = max over ranks (benchmark output), in microseconds below.
  - Per configuration and protocol: median, Q1, Q3 (linear interpolation) and a
    bootstrap 95% CI of the median (B resamples of repetitions, fixed seed).
  - Paired differences: within a configuration, repetition r gives all four
    protocols the same neighbour list (benchmark.c), so the difference
    t_A(r) - t_NBX(r) is paired. Reported: median difference and bootstrap 95% CI.

Outputs (out_dir):
  stats.csv, paired.csv
  reproduction: reproduction_scaling.pdf
  extension:    extension_skew.pdf, extension_size.pdf

Status: written but NOT yet executed on any cluster output (see docs/research_progress.md).
"""

import argparse
import csv
import glob
import itertools
import os
import random
import statistics
import sys
from collections import defaultdict

ALGOS = ["PEX", "PCX", "RSX", "NBX"]
PAIR_REF = "NBX"            # paired differences are reported as (protocol - NBX)
BOOT_B = 2000               # bootstrap resamples
BOOT_SEED = 1               # fixed seed: the CI is reproducible

EXPECT = {
    "reproduction": {"P": [8, 16, 32, 64], "k": [6], "msg_size": [512],
                     "d": [0.0], "reps": 1000},
    "extension":    {"P": [32], "k": [2], "msg_size": [64, 4096, 262144],
                     "d": [0.0, 0.5, 1.0], "reps": 200},
}

COLORS = {"PEX": "#2ca02c", "PCX": "#ff7f0e", "RSX": "#d62728", "NBX": "#1f77b4"}
MARKERS = {"PEX": "^", "PCX": "s", "RSX": "D", "NBX": "o"}


def fail(msg):
    print(f"ERROR: {msg}")
    sys.exit(1)


def load(raw_dir):
    """Load benchmark CSVs. A malformed row is an error, not a skipped row."""
    files = sorted(glob.glob(os.path.join(raw_dir, "*.csv")))
    if not files:
        fail(f"no CSV files in {raw_dir}")
    rows, bad = [], []
    for path in files:
        with open(path, newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                try:
                    rows.append({
                        "algo": row["algo"],
                        "P": int(row["P"]),
                        "k": int(row["k"]),
                        "msg_size": int(row["msg_size"]),
                        "d": round(float(row["d"]), 4),
                        "rep": int(row["rep"]),
                        "t_us": float(row["time_sec"]) * 1e6,
                    })
                except (KeyError, ValueError, TypeError):
                    bad.append(f"{path}:{reader.line_num}")
    if bad:
        fail(f"{len(bad)} malformed row(s), first: {bad[:5]}")
    return rows


def check_design(rows, sweep):
    """Return the list of problems; empty list means the data matches the design."""
    spec = EXPECT[sweep]
    problems = []
    seen = defaultdict(list)     # (cfg, algo) -> reps
    for r in rows:
        if (r["P"] not in spec["P"] or r["k"] not in spec["k"]
                or r["msg_size"] not in spec["msg_size"] or r["d"] not in spec["d"]):
            problems.append(f"row outside the {sweep} design: P={r['P']} k={r['k']} "
                            f"m={r['msg_size']} d={r['d']}")
            break
        if r["algo"] not in ALGOS:
            problems.append(f"unknown protocol {r['algo']}")
            break
        seen[(cfg_of(r), r["algo"])].append(r["rep"])
    for cfg in configs(spec):
        for a in ALGOS:
            reps = seen.get((cfg, a), [])
            if len(reps) != spec["reps"]:
                problems.append(f"config {cfg} {a}: {len(reps)} reps, expected {spec['reps']}")
            elif len(set(reps)) != len(reps):
                problems.append(f"config {cfg} {a}: duplicate repetitions")
    return problems


def cfg_of(r):
    return (r["P"], r["k"], r["msg_size"], r["d"])


def configs(spec):
    return list(itertools.product(spec["P"], spec["k"], spec["msg_size"], spec["d"]))


def quartiles(values):
    q1, _, q3 = statistics.quantiles(values, n=4, method="inclusive")
    return q1, q3


def bootstrap_median_ci(values, B=BOOT_B, seed=BOOT_SEED):
    rng = random.Random(seed)
    n = len(values)
    meds = sorted(statistics.median(rng.choices(values, k=n)) for _ in range(B))
    return meds[int(0.025 * (B - 1))], meds[int(0.975 * (B - 1))]


def build(rows):
    """(cfg, algo) -> {rep: t_us}"""
    data = defaultdict(dict)
    for r in rows:
        data[(cfg_of(r), r["algo"])][r["rep"]] = r["t_us"]
    return data


def summarise(data, cfgs):
    stat = {}
    for cfg in cfgs:
        for a in ALGOS:
            vals = [data[(cfg, a)][rep] for rep in sorted(data[(cfg, a)])]
            q1, q3 = quartiles(vals)
            lo, hi = bootstrap_median_ci(vals)
            stat[(cfg, a)] = {"n": len(vals), "median": statistics.median(vals),
                              "q1": q1, "q3": q3, "ci_lo": lo, "ci_hi": hi}
    return stat


def paired(data, cfgs):
    out = {}
    for cfg in cfgs:
        for a in ALGOS:
            if a == PAIR_REF:
                continue
            reps = sorted(data[(cfg, a)])
            diffs = [data[(cfg, a)][r] - data[(cfg, PAIR_REF)][r] for r in reps]
            lo, hi = bootstrap_median_ci(diffs)
            out[(cfg, a)] = {"n": len(diffs), "median_diff": statistics.median(diffs),
                             "ci_lo": lo, "ci_hi": hi}
    return out


def write_csv(path, header, lines):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(lines)
    print(f"  wrote {path}")


def draw_series(ax, stat, points):
    """points: list of (x, cfg). Error bars = bootstrap 95% CI of the median."""
    for a in ALGOS:
        xs, ys, lo, hi = [], [], [], []
        for x, cfg in points:
            s = stat[(cfg, a)]
            xs.append(x)
            ys.append(s["median"])
            lo.append(max(s["median"] - s["ci_lo"], 0.0))
            hi.append(max(s["ci_hi"] - s["median"], 0.0))
        ax.errorbar(xs, ys, yerr=[lo, hi], marker=MARKERS[a], color=COLORS[a],
                    label=a, capsize=2, lw=1.0)


def main():
    ap = argparse.ArgumentParser(description="DSDE statistics and figures.")
    ap.add_argument("raw_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--sweep", required=True, choices=sorted(EXPECT))
    args = ap.parse_args()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        fail("matplotlib is not available; install it or run the statistics on a machine that has it")

    rows = load(args.raw_dir)
    problems = check_design(rows, args.sweep)
    if problems:
        print(f"ERROR: data does not match the {args.sweep} design:")
        for p in problems[:20]:
            print(f"  - {p}")
        if len(problems) > 20:
            print(f"  ... and {len(problems) - 20} more")
        sys.exit(1)

    spec = EXPECT[args.sweep]
    cfgs = configs(spec)
    data = build(rows)
    stat = summarise(data, cfgs)
    pair = paired(data, cfgs)

    os.makedirs(args.out_dir, exist_ok=True)
    write_csv(os.path.join(args.out_dir, "stats.csv"),
              ["sweep", "P", "k", "msg_size", "d", "algo", "n", "median_us",
               "q1_us", "q3_us", "median_ci95_lo_us", "median_ci95_hi_us"],
              [[args.sweep, *cfg, a, s["n"], f"{s['median']:.3f}", f"{s['q1']:.3f}",
                f"{s['q3']:.3f}", f"{s['ci_lo']:.3f}", f"{s['ci_hi']:.3f}"]
               for (cfg, a), s in sorted(stat.items())])
    write_csv(os.path.join(args.out_dir, "paired.csv"),
              ["sweep", "P", "k", "msg_size", "d", "comparison", "n",
               "median_diff_us", "diff_ci95_lo_us", "diff_ci95_hi_us", "ci_excludes_zero"],
              [[args.sweep, *cfg, f"{a}-{PAIR_REF}", s["n"], f"{s['median_diff']:.3f}",
                f"{s['ci_lo']:.3f}", f"{s['ci_hi']:.3f}",
                int(s["ci_lo"] > 0 or s["ci_hi"] < 0)]
               for (cfg, a), s in sorted(pair.items())])

    if args.sweep == "reproduction":
        fig, ax = plt.subplots(figsize=(6, 4))
        pts = [(P, (P, 6, 512, 0.0)) for P in spec["P"]]
        draw_series(ax, stat, pts)
        ax.set_yscale("log")
        ax.set_xscale("log", base=2)
        ax.set_xlabel("Processes P")
        ax.set_ylabel("Time per round (us, log scale)")
        ax.set_title("Reproduction: k=6, m=512 B, uniform; median, 95% CI of median")
        ax.legend(fontsize=8)
        ax.grid(True, which="both", alpha=0.3)
        path = os.path.join(args.out_dir, "reproduction_scaling.pdf")
        fig.savefig(path, bbox_inches="tight")
        fig.savefig(path[:-4] + ".png", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(f"  wrote {path}")
    else:
        # skew panels: one per message size
        fig, axes = plt.subplots(1, len(spec["msg_size"]), figsize=(10, 3.6), sharey=True)
        for ax, m in zip(axes, spec["msg_size"]):
            pts = [(d, (32, 2, m, d)) for d in spec["d"]]
            draw_series(ax, stat, pts)
            ax.set_title(f"m = {m} B")
            ax.set_xlabel("Out-degree skew d")
            ax.grid(True, alpha=0.3)
        axes[0].set_ylabel("Time per round (us)")
        axes[0].legend(fontsize=8)
        fig.suptitle("Extension: P=32, k=2; median, 95% CI of median")
        path = os.path.join(args.out_dir, "extension_skew.pdf")
        fig.savefig(path, bbox_inches="tight")
        fig.savefig(path[:-4] + ".png", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(f"  wrote {path}")

        # size panels: one per skew level
        fig, axes = plt.subplots(1, len(spec["d"]), figsize=(10, 3.6), sharey=True)
        for ax, d in zip(axes, spec["d"]):
            pts = [(m, (32, 2, m, d)) for m in spec["msg_size"]]
            draw_series(ax, stat, pts)
            ax.set_xscale("log", base=2)
            ax.set_yscale("log")
            ax.set_title(f"d = {d}")
            ax.set_xlabel("Message size (bytes, log2)")
            ax.grid(True, which="both", alpha=0.3)
        axes[0].set_ylabel("Time per round (us, log)")
        axes[0].legend(fontsize=8)
        fig.suptitle("Extension: P=32, k=2; median, 95% CI of median")
        path = os.path.join(args.out_dir, "extension_size.pdf")
        fig.savefig(path, bbox_inches="tight")
        fig.savefig(path[:-4] + ".png", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print(f"  wrote {path}")

    print("Done.")


if __name__ == "__main__":
    main()
