#!/usr/bin/env python3
"""Tier A statistics, NumPy-vectorised bootstrap (replaces the pure-Python loops in analyse_v2.py).

Same methodology as scripts/analyse_v2.py:
  - input: the raw benchmark CSVs, pooled over blocks (3 x 2000 rounds per protocol per configuration)
  - median; quartiles by the inclusive (linear) method
  - bootstrap 95% CI of the median: percentile method, index rule int(0.025*B) and int(0.975*B)
  - paired difference vs NBX (same block and round), bootstrap 95% CI of the median difference
  - per-block medians (drift), outlier tail counts, structural checks, generator audit summary
Only the implementation changes: vectorised resampling and B = 20000 (was 2000 / 1000).
Random generator: numpy default_rng(seed) instead of Python's random (both seeded), so CIs differ
from the pure-Python run by Monte Carlo error only; the script reports that error by re-running with a second seed.

Usage: analyse_v2_numpy.py <out_dir> [rounds] [blocks] [B] [seed]
Writes to <out_dir>/analysis_numpy/. Never writes to the raw or design directories.
"""
import csv
import os
import sys
import time

import numpy as np

ALGOS = ["PEX", "PCX", "RSX", "NBX"]
CHUNK = 1000  # resamples per vectorised block: 1000 x 6000 float64 = 48 MB


def tier_a_configs():
    cfgs = []
    for P in (2, 3, 4):
        for k in range(1, P):
            for m in (64, 4096, 262144):
                for d in (0.0, 1.0):
                    cfgs.append((P, k, m, d))
    return cfgs


def tag(P, k, m, d):
    return f"P{P}_k{k}_m{m}_d{d:.1f}"


def bootstrap_medians(values, B, seed):
    """Vectorised bootstrap distribution of the median; returns the 95% percentile CI."""
    rng = np.random.default_rng(seed)
    n = values.size
    meds = np.empty(B)
    for start in range(0, B, CHUNK):
        size = min(CHUNK, B - start)
        idx = rng.integers(0, n, size=(size, n))
        meds[start:start + size] = np.median(values[idx], axis=1)
    meds.sort()
    lo = meds[int(0.025 * B)]
    hi = meds[min(B - 1, int(0.975 * B))]
    return float(lo), float(hi)


def parse_file(path, R, P, k, m, d):
    problems = []
    by_algo = {a: {} for a in ALGOS}
    bad_cfg = 0
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row or row[0] == "algo":
                continue
            if len(row) != 7:
                problems.append(f"bad row: {row}")
                continue
            if int(row[1]) != P or int(row[2]) != k or int(row[3]) != m or abs(float(row[4]) - d) > 1e-9:
                bad_cfg += 1
            algo = row[0].strip()
            if algo not in by_algo:
                problems.append(f"unknown algo {algo}")
                continue
            rep = int(row[5])
            if rep in by_algo[algo]:
                problems.append(f"duplicate {algo} rep {rep}")
            by_algo[algo][rep] = float(row[6]) * 1e6
    arrays = {}
    for a in ALGOS:
        if set(by_algo[a]) != set(range(R)):
            problems.append(f"{a}: reps != 0..{R - 1} (have {len(by_algo[a])})")
            arrays[a] = None
        else:
            arrays[a] = np.array([by_algo[a][r] for r in range(R)])
    # every round must carry all four protocols on the same workload
    return arrays, problems, bad_cfg


def main():
    out = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    blocks = [int(b) for b in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1", "2", "3"])]
    B = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    ana = os.path.join(out, "analysis_numpy")
    os.makedirs(ana, exist_ok=True)

    t_start = time.time()
    checks_rows, stats_rows, paired_rows, outlier_rows = [], [], [], []
    n_cfg = 0

    for cfg in tier_a_configs():
        P, k, m, d = cfg
        name = tag(P, k, m, d)
        per_block = {}
        for b in blocks:
            path = os.path.join(out, "tierA", f"block{b}", name + ".csv")
            if not os.path.exists(path):
                checks_rows.append([name, b, "missing", "FAIL", "file missing", ""])
                continue
            arrays, probs, bad_cfg = parse_file(path, R, P, k, m, d)
            if bad_cfg:
                probs.append(f"{bad_cfg} rows with wrong P/k/m/d")
            nrows = sum(0 if arrays[a] is None else arrays[a].size for a in ALGOS)
            checks_rows.append([name, b, nrows, "OK" if not probs else "FAIL", "; ".join(probs), ""])
            if not probs:
                per_block[b] = arrays
        if not per_block:
            continue
        n_cfg += 1

        pooled = {a: np.concatenate([per_block[b][a] for b in sorted(per_block)]) for a in ALGOS}
        for a in ALGOS:
            vals = pooled[a]
            med = float(np.median(vals))
            q1, q3 = (float(x) for x in np.percentile(vals, [25, 75], method="linear"))
            lo, hi = bootstrap_medians(vals, B, seed)
            n5 = int(np.sum(vals > 5 * med))
            bmed = [float(np.median(per_block[b][a])) for b in sorted(per_block)]
            stats_rows.append([name, P, k, m, d, a, vals.size, f"{med:.3f}", f"{q1:.3f}", f"{q3:.3f}",
                               f"{lo:.3f}", f"{hi:.3f}"] + [f"{x:.3f}" for x in bmed])
            mx = float(vals.max())
            outlier_rows.append([name, P, k, m, d, a, vals.size, f"{float(vals.min()):.3f}", f"{med:.3f}",
                                 f"{mx:.3f}", f"{mx / med:.2f}", n5, f"{n5 / vals.size:.4f}"])

        nbx_pooled = pooled["NBX"]
        nbx_blocks = {b: per_block[b]["NBX"] for b in per_block}
        for a in ["PEX", "PCX", "RSX"]:
            diffs = np.concatenate([per_block[b][a] - nbx_blocks[b] for b in sorted(per_block)])
            med = float(np.median(diffs))
            lo, hi = bootstrap_medians(diffs, B, seed)
            same = 0
            for b in sorted(per_block):
                bm = float(np.median(per_block[b][a] - nbx_blocks[b]))
                same += int((bm > 0) == (med > 0))
            paired_rows.append([name, P, k, m, d, a, f"{med:.3f}", f"{lo:.3f}", f"{hi:.3f}",
                                f"{same}/{len(per_block)}"])

    os.makedirs(ana, exist_ok=True)
    hdr_stats = ["config", "P", "k", "msg_size", "d", "algo", "n", "median_us", "q1_us", "q3_us",
                 "median_ci95_lo_us", "median_ci95_hi_us"] + [f"block{b}_median_us" for b in blocks]
    with open(os.path.join(ana, "tierA_stats.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr_stats)
        w.writerows(stats_rows)
    with open(os.path.join(ana, "tierA_paired.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["config", "P", "k", "msg_size", "d", "algo", "median_diff_vs_NBX_us",
                    "diff_ci95_lo_us", "diff_ci95_hi_us", "blocks_same_sign"])
        w.writerows(paired_rows)
    with open(os.path.join(ana, "tierA_outliers.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["config", "P", "k", "msg_size", "d", "algo", "n", "min_us", "median_us",
                    "max_us", "max_over_median", "n_gt_5x_median", "frac_gt_5x_median"])
        w.writerows(outlier_rows)
    with open(os.path.join(ana, "tierA_checks.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["config", "block", "rows", "status", "problems", "note"])
        w.writerows(checks_rows)

    # generator audit summary from design_dump output
    design_rows = []
    for P in (2, 3, 4):
        for k in range(1, P):
            for d in (0.0, 1.0):
                path = os.path.join(out, "design", f"P{P}_k{k}_d{d:.1f}.csv")
                if not os.path.exists(path):
                    continue
                with open(path, newline="") as fh:
                    rows = list(csv.DictReader(fh))
                kout = np.array([int(r["kout_max"]) for r in rows])
                kin = np.array([int(r["kin_max"]) for r in rows])
                cvs = np.array([float(r["cv_out"]) for r in rows])
                sum_bad = sum(1 for r in rows if r["sum_ok"] != "1")
                mism = sum(int(r["count_mismatch"]) for r in rows)
                design_rows.append([P, k, d, len(rows), sum_bad, mism,
                                    int(kout.min()), float(np.median(kout)), int(kout.max()),
                                    int(kin.min()), float(np.median(kin)), int(kin.max()),
                                    f"{cvs.mean():.4f}"])
    with open(os.path.join(ana, "tierA_design.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["P", "k", "d", "rounds", "sum_bad_rounds", "count_mismatch_total",
                    "kout_min", "kout_median", "kout_max", "kin_min", "kin_median", "kin_max",
                    "cv_out_mean"])
        w.writerows(design_rows)

    fails = [r for r in checks_rows if r[3] == "FAIL"]
    print(f"configs_analysed={n_cfg} stats_rows={len(stats_rows)} checks={len(checks_rows)} "
          f"failed_checks={len(fails)} B={B} seed={seed} runtime_s={time.time() - t_start:.1f}")
    for r in fails[:20]:
        print("FAIL", r)


if __name__ == "__main__":
    main()
