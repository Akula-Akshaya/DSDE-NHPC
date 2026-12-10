#!/usr/bin/env python3
"""Three-block comparison for the 18 extension configurations (observed only).

Reuses loaders and statistics from analyse_selection_blocks.py (read-only import).
Inputs (read-only):
  Block 1: results/wsl_openmpi/extension/raw + results/wsl_openmpi_extension_k6_12/raw
  Block 2: results/wsl_openmpi_extension_repeat_block2/raw
  Block 3: results/wsl_openmpi_extension_repeat_block3/raw (+ manifest.txt)
Output (new directory only): results/wsl_openmpi_selection_three_blocks/

Statistics: per-block medians; bootstrap 95% CI of each median (percentile, B=2000, seed 1) giving
within-block CI half-widths; between-block spread = max - min of the three medians; paired differences
for all six protocol pairs on identical round indices (B=2000, seed 1).

Decision rule (observed only):
  a protocol is the preferred protocol only if it is the fastest median in ALL THREE blocks, its paired
  CI excludes zero against every other protocol in ALL THREE blocks, AND no protocol median shifts by more
  than SHIFT_LIMIT_PCT between any two blocks. Otherwise the configuration is "inconclusive".
  SHIFT_LIMIT_PCT = 10 is a threshold chosen for this analysis, not a standard.
"""
import csv
import itertools
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyse_selection_blocks as base  # noqa: E402

PROJ = base.PROJ
OUT = os.path.join(PROJ, "results", "wsl_openmpi_selection_three_blocks")
B3 = os.path.join(PROJ, "results", "wsl_openmpi_extension_repeat_block3")
ALGOS = base.ALGOS
SHIFT_LIMIT_PCT = 10.0

KEYS = [(k, m, d) for k, ds in ((2, (0.0, 0.5, 1.0)), (6, (0.0, 0.5)), (12, (0.0,)))
        for m in (64, 4096, 262144) for d in ds]
PCX_CHECK = [(2, 64, 0.0), (2, 64, 0.5), (2, 64, 1.0), (6, 64, 0.0), (6, 64, 0.5), (12, 64, 0.0)]


def label(key):
    k, m, d = key
    return f"P32 k={k} m={m} d={d:.1f}"


def half_width(arr):
    lo, hi = base.boot_median_ci(arr)
    return (hi - lo) / 2.0


def write(name, header, rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def validation_rows():
    gate, timed = {}, {}
    with open(os.path.join(B3, "manifest.txt"), encoding="utf-8") as fh:
        for line in fh:
            mg = re.search(r"gate (\S+) rc=(\d+) ok=(\d+) bad=(\d+)", line)
            if mg:
                gate[mg.group(1)] = (mg.group(2), mg.group(3), mg.group(4))
            mt = re.search(r"timed (\S+) rc=(\d+) rows=(\d+)", line)
            if mt:
                timed[mt.group(1)] = (mt.group(2), mt.group(3))
    rows = []
    for key in KEYS:
        k, m, d = key
        tag = f"ext_P32_k{k}_m{m}_d{d:.1f}"
        path = os.path.join(B3, "raw", f"{tag}.csv")
        with open(path, encoding="utf-8") as fh:
            file_rows = sum(1 for _ in fh) - 1
        g = gate.get(tag, ("NA", "NA", "NA"))
        t = timed.get(tag, ("NA", "NA"))
        status = "PASS" if (g[0] == "0" and g[2] == "0" and t[0] == "0" and file_rows == 800) else "FAIL"
        rows.append([label(key), tag, g[0], g[1], g[2], t[0], t[1], file_rows, status])
    return rows


def main():
    b1 = base.config_arrays(1)
    b2 = base.config_arrays(2)
    b3 = {key: base.read_raw(os.path.join(B3, "raw", f"ext_P32_k{key[0]}_m{key[1]}_d{key[2]:.1f}.csv"), 200)
          for key in KEYS}
    blocks = [b1, b2, b3]
    write("validation.csv", ["configuration", "tag", "gate_rc", "gate_ok", "gate_bad",
                             "timed_rc", "manifest_rows", "file_rows", "status"], validation_rows())

    med_rows, rank_rows, pair_rows, pcx_rows, dec_rows = [], [], [], [], []
    summary = {"preferred": 0, "session_dependent": 0, "inconclusive": 0}

    for key in KEYS:
        lab = label(key)
        arrs = [bl[key] for bl in blocks]
        meds = [{a: float(np.median(arr[a])) for a in ALGOS} for arr in arrs]
        hws = [{a: half_width(arr[a]) for a in ALGOS} for arr in arrs]

        # ---- medians, shifts, between-block spread vs within-block CI ----
        max_shift = 0.0
        for a in ALGOS:
            m1, m2, m3 = meds[0][a], meds[1][a], meds[2][a]
            p12 = 100.0 * (m2 - m1) / m1
            p23 = 100.0 * (m3 - m2) / m2
            p13 = 100.0 * (m3 - m1) / m1
            max_shift = max(max_shift, abs(p12), abs(p23), abs(p13))
            spread = max(m1, m2, m3) - min(m1, m2, m3)
            mean_hw = np.mean([hws[0][a], hws[1][a], hws[2][a]])
            med_rows.append([lab, a, f"{m1:.3f}", f"{m2:.3f}", f"{m3:.3f}",
                             f"{p12:+.2f}", f"{p23:+.2f}", f"{p13:+.2f}", f"{spread:.3f}",
                             f"{hws[0][a]:.3f}", f"{hws[1][a]:.3f}", f"{hws[2][a]:.3f}",
                             f"{spread / mean_hw:.2f}"])

        # ---- rankings ----
        orders = [sorted(ALGOS, key=lambda a: meds[i][a]) for i in range(3)]
        winners = [o[0] for o in orders]
        order_same = orders[0] == orders[1] == orders[2]
        fastest_same = len(set(winners)) == 1
        rank_rows.append([lab, ">".join(orders[0]), ">".join(orders[1]), ">".join(orders[2]),
                          winners[0], winners[1], winners[2],
                          "same" if fastest_same else "changes",
                          "same" if order_same else "differs"])

        # ---- paired comparisons, all six pairs, per block ----
        pairs = []
        for bi, arr in enumerate(arrs):
            pair_ok = {}
            for a, b in itertools.combinations(ALGOS, 2):
                mdiff, lo, hi = base.pair_stats(arr[a], arr[b])
                pair_ok[(a, b)] = (mdiff, lo, hi)
                excl = "yes" if (lo > 0 or hi < 0) else "no"
                pair_rows.append([lab, f"block{bi + 1}", f"{a}-{b}", f"{mdiff:.3f}", f"{lo:.3f}", f"{hi:.3f}", excl])
            pairs.append(pair_ok)

        # ---- decision ----
        def beats_all(bi, w):
            pair = pairs[bi]
            for other in ALGOS:
                if other == w:
                    continue
                if (w, other) in pair:
                    _, _, hi = pair[(w, other)]
                    if not hi < 0:
                        return False
                else:
                    _, lo, _ = pair[(other, w)]
                    if not lo > 0:
                        return False
            return True

        candidate = None
        if fastest_same and all(beats_all(bi, winners[0]) for bi in range(3)):
            candidate = winners[0]
        if candidate is None:
            decision = "inconclusive: " + ("fastest differs across blocks" if not fastest_same
                                          else "fastest not separated from all others in every block")
            summary["inconclusive"] += 1
        elif max_shift > SHIFT_LIMIT_PCT:
            decision = (f"inconclusive: {candidate} fastest and separated in all blocks, "
                        f"but session-dependent (max median shift {max_shift:.1f}% > {SHIFT_LIMIT_PCT:.0f}%)")
            summary["session_dependent"] += 1
        else:
            decision = f"{candidate} preferred (3 blocks; CI excludes 0 vs all; max shift {max_shift:.1f}%)"
            summary["preferred"] += 1
        dec_rows.append([lab, winners[0], winners[1], winners[2], f"{max_shift:.2f}", decision])

        # ---- PCX check for the six 64-byte configurations ----
        if key in PCX_CHECK:
            for bi in range(3):
                pair = pairs[bi]
                for other in ALGOS:
                    if other == "PCX":
                        continue
                    if ("PCX", other) in pair:
                        mdiff, lo, hi = pair[("PCX", other)]
                    else:
                        mm, lo0, hi0 = pair[(other, "PCX")]
                        mdiff, lo, hi = -mm, -hi0, -lo0  # express as PCX minus other
                    pcx_rows.append([lab, f"block{bi + 1}", winners[bi] == "PCX", f"PCX-{other}",
                                     f"{mdiff:.3f}", f"{lo:.3f}", f"{hi:.3f}", "yes" if hi < 0 else "no"])

    write("medians_3block.csv", ["configuration", "algo", "median_block1_us", "median_block2_us", "median_block3_us",
                                 "pct_b1_to_b2", "pct_b2_to_b3", "pct_b1_to_b3", "between_block_spread_us",
                                 "ci_halfwidth_block1_us", "ci_halfwidth_block2_us", "ci_halfwidth_block3_us",
                                 "spread_over_mean_ci_halfwidth"], med_rows)
    write("rankings_3block.csv", ["configuration", "order_block1", "order_block2", "order_block3",
                                  "fastest_block1", "fastest_block2", "fastest_block3",
                                  "fastest_across_blocks", "full_order_across_blocks"], rank_rows)
    write("pairwise_3block.csv", ["configuration", "block", "pair", "median_diff_us",
                                  "ci95_lo_us", "ci95_hi_us", "ci_excludes_zero"], pair_rows)
    write("pcx_64byte_check.csv", ["configuration", "block", "pcx_fastest_in_block", "comparison",
                                   "median_diff_us", "ci95_lo_us", "ci95_hi_us", "pcx_faster_ci_excludes_zero"],
          pcx_rows)
    write("decision_3block.csv", ["configuration", "fastest_block1", "fastest_block2", "fastest_block3",
                                  "max_median_shift_pct", "decision"], dec_rows)
    print(f"configurations={len(KEYS)} preferred={summary['preferred']} "
          f"session_dependent={summary['session_dependent']} inconclusive={summary['inconclusive']}")


if __name__ == "__main__":
    main()
