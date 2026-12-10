#!/usr/bin/env python3
"""Combined P=32 extension analysis: existing k=2 (complete) + new k=6, k=12 (valid subset).

Reads (read-only):
  results/wsl_openmpi/extension/raw/ext_P32_k2_m{m}_d{d}.csv      k=2, 9 configurations
  results/wsl_openmpi_extension_k6_12/raw/ext_P32_k{k}_m{m}_d{d}.csv  k=6/12, valid subset
  results/wsl_openmpi_extension_k6_12/design/*.csv                 generator audit for k=6/12
Writes only to results/wsl_openmpi_extension_combined/ (new directory).

Methodology (same as scripts/plot_results.py for the extension sweep): median; quartiles by the
inclusive method; bootstrap 95% CI of the median (percentile, B=2000, seed 1); paired differences
vs NBX on the same round; 200 rounds per protocol per configuration, one block.
Configurations with a saturated degree cap are listed as infeasible and are not analysed.

Usage: analyse_extension_combined.py
"""
import csv
import os
import statistics
import sys

import numpy as np

PROJ = r"c:\college\sem5\nhpc\nhpc_project"
OUT = os.path.join(PROJ, "results", "wsl_openmpi_extension_combined")
K2_RAW = os.path.join(PROJ, "results", "wsl_openmpi", "extension", "raw")
NEW_RAW = os.path.join(PROJ, "results", "wsl_openmpi_extension_k6_12", "raw")
NEW_DESIGN = os.path.join(PROJ, "results", "wsl_openmpi_extension_k6_12", "design")
ALGOS = ["PEX", "PCX", "RSX", "NBX"]
R = 200
B = 2000
SEED = 1
MSIZES = [64, 4096, 262144]
DS = [0.0, 0.5, 1.0]
KS = [2, 6, 12]
INFEASIBLE = {(6, 1.0), (12, 0.5), (12, 1.0)}  # saturated degree cap (see design audit)


def dtag(d):
    return f"{d:.1f}"


def raw_path(k, m, d):
    if k == 2:
        return os.path.join(K2_RAW, f"ext_P32_k2_m{m}_d{dtag(d)}.csv")
    return os.path.join(NEW_RAW, f"ext_P32_k{k}_m{m}_d{dtag(d)}.csv")


def load(path, k, m, d):
    arrays = {a: {} for a in ALGOS}
    problems = []
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row or row[0] == "algo":
                continue
            algo = row[0].strip()
            if algo not in arrays or len(row) != 7:
                problems.append(f"bad row {row[:2]}")
                continue
            if int(row[1]) != 32 or int(row[2]) != k or int(row[3]) != m or abs(float(row[4]) - d) > 1e-9:
                problems.append("config mismatch")
            rep = int(row[5])
            if rep in arrays[algo]:
                problems.append(f"duplicate {algo} rep {rep}")
            arrays[algo][rep] = float(row[6]) * 1e6
    out = {}
    for a in ALGOS:
        if set(arrays[a]) != set(range(R)):
            problems.append(f"{a}: reps != 0..{R - 1}")
            out[a] = None
        else:
            out[a] = np.array([arrays[a][r] for r in range(R)])
    return out, problems


def boot_ci(values):
    rng = np.random.default_rng(SEED)
    n = values.size
    idx = rng.integers(0, n, size=(B, n))
    meds = np.sort(np.median(values[idx], axis=1))
    return float(meds[int(0.025 * B)]), float(meds[min(B - 1, int(0.975 * B))])


def main():
    os.makedirs(OUT, exist_ok=True)
    status_rows, stats_rows, paired_rows, data = [], [], [], {}

    for k in KS:
        for m in MSIZES:
            for d in DS:
                tag = f"k{k}_m{m}_d{dtag(d)}"
                if (k, d) in INFEASIBLE:
                    status_rows.append([k, m, d, "infeasible", "degree cap saturates (top rank at P-1=31 in all 200 rounds)"])
                    continue
                path = raw_path(k, m, d)
                if not os.path.exists(path):
                    status_rows.append([k, m, d, "missing", "raw file not found"])
                    continue
                arr, probs = load(path, k, m, d)
                if probs:
                    status_rows.append([k, m, d, "FAILED CHECK", "; ".join(probs)])
                    continue
                status_rows.append([k, m, d, "complete", f"800 rows, 4 protocols x {R} rounds"])
                data[(k, m, d)] = arr
                for a in ALGOS:
                    v = arr[a]
                    med = float(np.median(v))
                    q1, q3 = (float(x) for x in np.percentile(v, [25, 75], method="linear"))
                    lo, hi = boot_ci(v)
                    stats_rows.append([k, m, d, a, R, f"{med:.3f}", f"{q1:.3f}", f"{q3:.3f}", f"{lo:.3f}", f"{hi:.3f}"])
                nbx = arr["NBX"]
                for a in ["PEX", "PCX", "RSX"]:
                    diff = arr[a] - nbx
                    lo, hi = boot_ci(diff)
                    paired_rows.append([k, m, d, a, f"{float(np.median(diff)):.3f}", f"{lo:.3f}", f"{hi:.3f}"])

    # skew ratio d/d=0 for each k and m (medians; CI by independent bootstraps of each median)
    ratio_rows = []
    for k in KS:
        for m in MSIZES:
            if (k, m, 0.0) not in data:
                continue
            for d in [0.5, 1.0]:
                if (k, m, d) not in data:
                    continue
                for a in ALGOS:
                    base = data[(k, m, 0.0)][a]
                    cur = data[(k, m, d)][a]
                    r = float(np.median(cur) / np.median(base))
                    rng = np.random.default_rng(SEED)
                    rb = np.median(base[rng.integers(0, base.size, (B, base.size))], axis=1)
                    rc = np.median(cur[rng.integers(0, cur.size, (B, cur.size))], axis=1)
                    rs = np.sort(rc / rb)
                    ratio_rows.append([k, m, d, a, f"{r:.3f}", f"{rs[int(0.025 * B)]:.3f}", f"{rs[min(B - 1, int(0.975 * B))]:.3f}"])

    # generator audit summary for k=2 (regenerated, read-only), and k=6/12 from the new design audit
    design_rows = []
    for k, d in [(2, 0.0), (2, 0.5), (2, 1.0), (6, 0.0), (6, 0.5), (6, 1.0), (12, 0.0), (12, 0.5), (12, 1.0)]:
        p = os.path.join(NEW_DESIGN, f"P32_k{k}_d{dtag(d)}.csv")
        if not os.path.exists(p):
            design_rows.append([k, d, "not audited (infeasible; not run)", "", "", "", ""])
            continue
        with open(p, newline="") as fh:
            rows = list(csv.DictReader(fh))
        ko = np.array([int(r["kout_max"]) for r in rows])
        cv = np.array([float(r["cv_out"]) for r in rows])
        design_rows.append([k, d, len(rows), int(ko.min()), int(ko.max()), f"{cv.mean():.4f}",
                            sum(1 for r in rows if r["sum_ok"] != "1") + sum(int(r["count_mismatch"]) for r in rows)])

    def write(name, header, rows):
        with open(os.path.join(OUT, name), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)

    write("status.csv", ["k", "msg_size", "d", "status", "note"], status_rows)
    write("stats.csv", ["k", "msg_size", "d", "algo", "n", "median_us", "q1_us", "q3_us",
                        "median_ci95_lo_us", "median_ci95_hi_us"], stats_rows)
    write("paired_vs_NBX.csv", ["k", "msg_size", "d", "algo", "median_diff_us", "diff_ci95_lo_us", "diff_ci95_hi_us"],
          paired_rows)
    write("skew_ratio.csv", ["k", "msg_size", "d", "algo", "ratio_to_d0", "ratio_ci95_lo", "ratio_ci95_hi"], ratio_rows)
    write("generator_audit.csv", ["k", "d", "rounds", "kout_min", "kout_max", "cv_out_mean", "sum_or_mismatch_errors"],
          design_rows)

    n_complete = sum(1 for r in status_rows if r[3] == "complete")
    n_inf = sum(1 for r in status_rows if r[3] == "infeasible")
    print(f"complete={n_complete} infeasible={n_inf} total={len(status_rows)}")


if __name__ == "__main__":
    main()
