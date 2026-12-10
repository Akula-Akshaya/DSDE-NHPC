#!/usr/bin/env python3
"""Observed-only protocol-selection analysis and between-block comparison.

Inputs (read-only):
  Reproduction (1 block, 1000 rounds): results/wsl_openmpi/reproduction/raw/repro_P{P}_k6_m512_d0.0.csv, P=8,16,32,64
  Extension block 1 (200 rounds):      results/wsl_openmpi/extension/raw/ext_P32_k2_*.csv
                                       results/wsl_openmpi_extension_k6_12/raw/ext_P32_k{6,12}_*.csv
  Extension block 2 (200 rounds):      results/wsl_openmpi_extension_repeat_block2/raw/ext_P32_k*_*.csv
Output (new directory only): results/wsl_openmpi_selection_analysis/

Statistics: medians; normalised slowdown = median / fastest median; paired differences for all six
protocol pairs on identical rounds (same workload); bootstrap 95% CI of the paired median difference
(percentile, B=2000, seed 1). Between-block change: median_block2 vs median_block1 with the
within-block CI widths reported alongside.

Decision rule (observed only): a protocol is declared the preferred protocol of a configuration only if
it has the lowest median in BOTH blocks AND its paired difference against every other protocol has a
95% CI that excludes zero in BOTH blocks. Otherwise the configuration is reported as inconclusive.
Reproduction points have one block and are reported as single-block, never as confirmed.
"""
import csv
import itertools
import os

import numpy as np

PROJ = r"c:\college\sem5\nhpc\nhpc_project"
OUT = os.path.join(PROJ, "results", "wsl_openmpi_selection_analysis")
ALGOS = ["PEX", "PCX", "RSX", "NBX"]
B = 2000
SEED = 1


def read_raw(path, rounds):
    arr = {a: {} for a in ALGOS}
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row or row[0] == "algo":
                continue
            arr[row[0].strip()][int(row[5])] = float(row[6]) * 1e6
    out = {}
    for a in ALGOS:
        if sorted(arr[a]) != list(range(rounds)):
            raise SystemExit(f"{path}: {a} incomplete")
        out[a] = np.array([arr[a][r] for r in range(rounds)])
    return out


def boot_median_ci(values):
    rng = np.random.default_rng(SEED)
    n = values.size
    idx = rng.integers(0, n, size=(B, n))
    meds = np.sort(np.median(values[idx], axis=1))
    return float(meds[int(0.025 * B)]), float(meds[min(B - 1, int(0.975 * B))])


def config_arrays(block):
    """Return {(label, k, m, d): {algo: array}} for one block."""
    res = {}
    if block == 1:
        for k in (2,):
            for m in (64, 4096, 262144):
                for d in (0.0, 0.5, 1.0):
                    p = os.path.join(PROJ, "results", "wsl_openmpi", "extension", "raw", f"ext_P32_k{k}_m{m}_d{d:.1f}.csv")
                    res[(k, m, d)] = read_raw(p, 200)
        for k in (6, 12):
            for m in (64, 4096, 262144):
                for d in (0.0, 0.5):
                    if k == 12 and d > 0:
                        continue
                    p = os.path.join(PROJ, "results", "wsl_openmpi_extension_k6_12", "raw", f"ext_P32_k{k}_m{m}_d{d:.1f}.csv")
                    res[(k, m, d)] = read_raw(p, 200)
    else:
        base = os.path.join(PROJ, "results", "wsl_openmpi_extension_repeat_block2", "raw")
        for k, ds in ((2, (0.0, 0.5, 1.0)), (6, (0.0, 0.5)), (12, (0.0,))):
            for m in (64, 4096, 262144):
                for d in ds:
                    res[(k, m, d)] = read_raw(os.path.join(base, f"ext_P32_k{k}_m{m}_d{d:.1f}.csv"), 200)
    return res


def pair_stats(a_arr, b_arr):
    diff = a_arr - b_arr          # paired on the same round index (same workload)
    med = float(np.median(diff))
    lo, hi = boot_median_ci(diff)
    return med, lo, hi


def main():
    os.makedirs(OUT, exist_ok=True)
    b1 = config_arrays(1)
    b2 = config_arrays(2)
    keys = sorted(set(b1) & set(b2))  # the 18 configurations measured in both blocks
    repro = {}
    for P in (8, 16, 32, 64):
        p = os.path.join(PROJ, "results", "wsl_openmpi", "reproduction", "raw", f"repro_P{P}_k6_m512_d0.0.csv")
        repro[("P", P)] = read_raw(p, 1000)

    # ---- per-configuration summary: slowdowns, pairwise, decision, per block ----
    slow_rows, pair_rows, decision_rows, between_rows = [], [], [], []

    def analyse(label, arr_by_block, blocks):
        """arr_by_block: list of dicts {algo: array}; blocks: list of block names"""
        medians = [{a: float(np.median(arr[a])) for a in ALGOS} for arr in arr_by_block]
        best_per_block = []
        ok_all_blocks = True
        winners = []
        for bi, (name, arr) in enumerate(zip(blocks, arr_by_block)):
            med = medians[bi]
            fastest = min(med, key=med.get)
            winners.append(fastest)
            for a in ALGOS:
                slow_rows.append([label, name, a, f"{med[a]:.3f}", f"{med[a] / med[fastest]:.3f}", fastest])
            # all six pairwise paired comparisons on identical rounds
            pair_ok = {}
            for a, b in itertools.combinations(ALGOS, 2):
                m, lo, hi = pair_stats(arr[a], arr[b])
                excl = (lo > 0) or (hi < 0)
                pair_ok[(a, b)] = (m, lo, hi, excl)
                pair_rows.append([label, name, f"{a}-{b}", f"{m:.3f}", f"{lo:.3f}", f"{hi:.3f}", "yes" if excl else "no"])
            best_per_block.append((fastest, pair_ok))
        # decision: same winner in every block, and CI excludes zero for every other protocol in every block
        winner_same = len(set(winners)) == 1
        if len(arr_by_block) == 1:
            w = winners[0]
            pair_ok = best_per_block[0][1]
            beats_all = True
            for other in ALGOS:
                if other == w:
                    continue
                key = (w, other) if (w, other) in pair_ok else (other, w)
                m, lo, hi, excl = pair_ok[key]
                favours = (m < 0) if key[0] == w else (m > 0)
                beats_all = beats_all and excl and favours
            decision = (f"single block only: {w} fastest, CI excludes 0 vs all" if beats_all
                        else f"single block only: {w} fastest, not separated from all others")
            decision_rows.append([label, w, decision])
            return
        if winner_same:
            w = winners[0]
            for bi, (fastest, pair_ok) in enumerate(best_per_block):
                for other in ALGOS:
                    if other == w:
                        continue
                    key = (w, other) if (w, other) in pair_ok else (other, w)
                    m, lo, hi, excl = pair_ok[key]
                    # the sign must favour w: lo>0 if key is (other,w) means other-w>0 => w faster
                    favours = (m < 0) if key[0] == w else (m > 0)
                    if not (excl and favours):
                        ok_all_blocks = False
            decision = f"{w} preferred (both blocks, CI excludes 0 vs all)" if ok_all_blocks else "inconclusive (same fastest, pairwise CI not clear)"
        else:
            decision = f"inconclusive (fastest differs: {winners[0]} vs {winners[1]})" if len(winners) > 1 else "single block"
        decision_rows.append([label, "; ".join(winners), decision])

    for key in keys:
        k, m, d = key
        lab = f"P32 k={k} m={m} d={d:.1f}"
        analyse(lab, [b1[key], b2[key]], ["block1", "block2"])

    for P in (8, 16, 32, 64):
        arr = repro[("P", P)]
        lab = f"P={P} k=6 m=512 d=0.0 (reproduction)"
        analyse(lab, [arr], ["block1 only"])

    # ---- between-block comparison ----
    for key in keys:
        k, m, d = key
        lab = f"P32 k={k} m={m} d={d:.1f}"
        med1 = {a: float(np.median(b1[key][a])) for a in ALGOS}
        med2 = {a: float(np.median(b2[key][a])) for a in ALGOS}
        r1 = sorted(ALGOS, key=lambda a: med1[a])
        r2 = sorted(ALGOS, key=lambda a: med2[a])
        for a in ALGOS:
            lo1, hi1 = boot_median_ci(b1[key][a])
            lo2, hi2 = boot_median_ci(b2[key][a])
            change = 100.0 * (med2[a] - med1[a]) / med1[a]
            between_rows.append([lab, a, f"{med1[a]:.3f}", f"{med2[a]:.3f}", f"{change:+.2f}",
                                 f"{hi1 - lo1:.3f}", f"{hi2 - lo2:.3f}",
                                 f"{abs(med2[a] - med1[a]) / max((hi1 - lo1) / 2, 1e-9):.2f}"])
        # rank reversal for the full order and for the fastest protocol
        order_same = r1 == r2
        top_same = r1[0] == r2[0]
        decision_rows.append([lab + " [between-block]", f"block1 order {'>'.join(r1)}; block2 order {'>'.join(r2)}",
                              f"order {'same' if order_same else 'differs'}; fastest {'same' if top_same else 'changes'}"])

    def write(name, header, rows):
        with open(os.path.join(OUT, name), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)

    write("slowdown.csv", ["configuration", "block", "algo", "median_us", "slowdown_vs_fastest", "fastest"], slow_rows)
    write("pairwise_paired.csv", ["configuration", "block", "pair", "median_diff_us", "ci95_lo_us", "ci95_hi_us", "ci_excludes_zero"], pair_rows)
    write("decision.csv", ["configuration", "winners_or_orders", "decision"], decision_rows)
    write("between_block.csv", ["configuration", "algo", "median_block1_us", "median_block2_us", "change_pct",
                                "ci_width_block1_us", "ci_width_block2_us", "abs_change_over_half_ci1"], between_rows)

    n_pref = sum(1 for r in decision_rows if r[2].startswith(("PEX preferred", "PCX preferred", "RSX preferred", "NBX preferred")))
    print(f"configurations={len(keys)} reproduction points={len(repro)} preferred(both blocks)={n_pref}")


if __name__ == "__main__":
    main()
