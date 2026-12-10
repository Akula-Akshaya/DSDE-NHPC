#!/usr/bin/env python3
"""Statistics for the v2 local sweep (Tier A: P = 2, 3, 4; no oversubscription).

Standard library only (WSL has no numpy). Reads the raw benchmark CSVs and the
design audit CSVs under <out_dir> and writes:
  analysis/tierA_checks.csv    per-file structural checks (rows, reps, same workload per round)
  analysis/tierA_stats.csv     per configuration and protocol: pooled median, quartiles, bootstrap CI,
                               per-block medians (drift)
  analysis/tierA_paired.csv    per configuration and protocol: paired difference vs NBX (same block and round)
  analysis/tierA_outliers.csv  min, median, max and tail counts per configuration and protocol
  analysis/tierA_design.csv    generator audit summary per (P, k, d) over all rounds

Usage: analyse_v2.py <out_dir> [rounds] [blocks]
"""
import csv
import os
import random
import statistics
import sys

ALGOS = ["PEX", "PCX", "RSX", "NBX"]
BOOT_SEED = 1
B_MEDIAN = 2000   # bootstrap resamples for the median CI (as in v1)
B_PAIRED = 1000   # bootstrap resamples for paired differences (cost; stated in report)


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


def bootstrap_ci(values, B, seed=BOOT_SEED):
    rng = random.Random(seed)
    n = len(values)
    meds = []
    for _ in range(B):
        sample = [values[rng.randrange(n)] for _ in range(n)]
        meds.append(statistics.median(sample))
    meds.sort()
    lo = meds[int(0.025 * B)]
    hi = meds[min(B - 1, int(0.975 * B))]
    return lo, hi


def quartiles(values):
    q = statistics.quantiles(values, n=4, method="inclusive")
    return q[0], q[2]


def read_raw(path, R):
    """Return ({algo: {rep: time_us}}, problems list)."""
    problems = []
    by_algo = {a: {} for a in ALGOS}
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row or row[0] == "algo":
                continue
            if len(row) != 7:
                problems.append(f"bad row: {row}")
                continue
            algo = row[0].strip()
            if algo not in by_algo:
                problems.append(f"unknown algo {algo}")
                continue
            rep = int(row[5])
            if rep in by_algo[algo]:
                problems.append(f"duplicate {algo} rep {rep}")
            by_algo[algo][rep] = float(row[6]) * 1e6
    for a in ALGOS:
        if set(by_algo[a]) != set(range(R)):
            problems.append(f"{a}: reps != 0..{R - 1} (have {len(by_algo[a])})")
    return by_algo, problems


def main():
    out = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    blocks = [int(b) for b in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1", "2", "3"])]
    ana = os.path.join(out, "analysis")
    os.makedirs(ana, exist_ok=True)

    cfgs = tier_a_configs()
    checks_rows = []
    stats_rows = []
    paired_rows = []
    outlier_rows = []

    for cfg in cfgs:
        P, k, m, d = cfg
        name = tag(P, k, m, d)
        per_block = {}   # block -> {algo: {rep: t}}
        for b in blocks:
            path = os.path.join(out, "tierA", f"block{b}", name + ".csv")
            if not os.path.exists(path):
                checks_rows.append([name, b, "missing", "", "", "FAIL"])
                continue
            data, probs = read_raw(path, R)
            # every round must carry all four protocols on the same workload (same P, k, m, d)
            with open(path, newline="") as fh:
                cfg_bad = 0
                for row in csv.reader(fh):
                    if not row or row[0] == "algo":
                        continue
                    if (int(row[1]) != P or int(row[2]) != k or int(row[3]) != m
                            or abs(float(row[4]) - d) > 1e-9):
                        cfg_bad += 1
            if cfg_bad:
                probs.append(f"{cfg_bad} rows with wrong P/k/m/d")
            nrows = sum(len(data[a]) for a in ALGOS)
            status = "OK" if not probs else "FAIL"
            checks_rows.append([name, b, nrows, status, "; ".join(probs), ""])
            per_block[b] = data

        if not per_block:
            continue

        # pooled per-protocol values
        pooled = {a: [] for a in ALGOS}
        block_med = {a: {} for a in ALGOS}
        for b, data in per_block.items():
            for a in ALGOS:
                vals = [data[a][r] for r in range(R)]
                block_med[a][b] = statistics.median(vals)
                pooled[a].extend(vals)

        for a in ALGOS:
            vals = pooled[a]
            med = statistics.median(vals)
            q1, q3 = quartiles(vals)
            lo, hi = bootstrap_ci(vals, B_MEDIAN)
            srt = sorted(vals)
            mx = srt[-1]
            n5 = sum(1 for v in vals if v > 5 * med)
            stats_rows.append([name, P, k, m, d, a, len(vals), f"{med:.3f}", f"{q1:.3f}", f"{q3:.3f}",
                               f"{lo:.3f}", f"{hi:.3f}"]
                              + [f"{block_med[a][b]:.3f}" for b in sorted(per_block)])
            outlier_rows.append([name, P, k, m, d, a, len(vals), f"{srt[0]:.3f}", f"{med:.3f}",
                                 f"{mx:.3f}", f"{mx / med:.2f}", n5, f"{n5 / len(vals):.4f}"])

        # paired differences vs NBX: same block, same round -> same workload
        for a in ["PEX", "PCX", "RSX"]:
            diffs = []
            for b, data in per_block.items():
                for r in range(R):
                    diffs.append(data[a][r] - data["NBX"][r])
            med = statistics.median(diffs)
            lo, hi = bootstrap_ci(diffs, B_PAIRED)
            # blocks in which the sign of the block median difference agrees with the pooled one
            signs = []
            for b, data in per_block.items():
                bm = statistics.median([data[a][r] - data["NBX"][r] for r in range(R)])
                signs.append((bm > 0) == (med > 0))
            paired_rows.append([name, P, k, m, d, a, f"{med:.3f}", f"{lo:.3f}", f"{hi:.3f}",
                                f"{sum(signs)}/{len(signs)}"])

    with open(os.path.join(ana, "tierA_checks.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["config", "block", "rows", "status", "problems", "note"])
        w.writerows(checks_rows)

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

    # generator audit summary (design_dump output)
    design_rows = []
    for P in (2, 3, 4):
        for k in range(1, P):
            for d in (0.0, 1.0):
                path = os.path.join(out, "design", f"P{P}_k{k}_d{d:.1f}.csv")
                if not os.path.exists(path):
                    continue
                rows = []
                with open(path, newline="") as fh:
                    rd = csv.DictReader(fh)
                    rows = list(rd)
                kout = [int(r["kout_max"]) for r in rows]
                kin = [int(r["kin_max"]) for r in rows]
                cvs = [float(r["cv_out"]) for r in rows]
                sum_bad = sum(1 for r in rows if r["sum_ok"] != "1")
                mism = sum(int(r["count_mismatch"]) for r in rows)
                design_rows.append([P, k, d, len(rows), sum_bad, mism,
                                    min(kout), statistics.median(kout), max(kout),
                                    min(kin), statistics.median(kin), max(kin),
                                    f"{statistics.mean(cvs):.4f}"])
    with open(os.path.join(ana, "tierA_design.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["P", "k", "d", "rounds", "sum_bad_rounds", "count_mismatch_total",
                    "kout_min", "kout_median", "kout_max", "kin_min", "kin_median", "kin_max",
                    "cv_out_mean"])
        w.writerows(design_rows)

    fails = [r for r in checks_rows if r[3] == "FAIL" or r[2] == "missing"]
    print(f"configs={len(cfgs)} stats_rows={len(stats_rows)} checks={len(checks_rows)} failed_checks={len(fails)}")
    for r in fails[:20]:
        print("FAIL", r)


if __name__ == "__main__":
    main()
