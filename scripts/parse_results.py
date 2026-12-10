#!/usr/bin/env python3
"""
parse_results.py -- Aggregate raw CSV files from DSDE benchmark runs.

Usage:
    python3 parse_results.py <results/raw/> [output.csv]

Output CSV columns:
    algo, P, k, msg_size, d, rep, time_sec

Also prints a summary table (median and p95 times in microseconds).
"""

import sys
import os
import glob
import csv
import statistics
from collections import defaultdict


def load_all_csvs(raw_dir):
    """Load all benchmark CSV rows. Malformed rows are NOT silently dropped:
    each is reported with its file and line number, and the total is printed."""
    rows = []
    skipped = []
    for path in sorted(glob.glob(os.path.join(raw_dir, "*.csv"))):
        with open(path, newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                try:
                    rows.append({
                        "algo":     row["algo"],
                        "P":        int(row["P"]),
                        "k":        int(row["k"]),
                        "msg_size": int(row["msg_size"]),
                        "d":        float(row["d"]),
                        "rep":      int(row["rep"]),
                        "time_sec": float(row["time_sec"]),
                    })
                except (KeyError, ValueError, TypeError):
                    skipped.append((path, reader.line_num, row))
    if skipped:
        print(f"WARNING: {len(skipped)} malformed row(s) were NOT loaded:")
        for path, line, row in skipped[:20]:
            print(f"  {path}:{line}: {row}")
        if len(skipped) > 20:
            print(f"  ... and {len(skipped) - 20} more")
    return rows


def summarise(rows):
    groups = defaultdict(list)
    for r in rows:
        key = (r["algo"], r["P"], r["k"], r["msg_size"], r["d"])
        groups[key].append(r["time_sec"])

    print(f"{'algo':<6} {'P':>5} {'k':>4} {'msg':>8} {'d':>5}  "
          f"{'median_us':>12} {'p95_us':>12} {'n':>4}")
    print("-" * 70)

    for key in sorted(groups.keys()):
        algo, P, k, msg_size, d = key
        times = sorted(groups[key])
        med = statistics.median(times) * 1e6
        idx95 = min(int(0.95 * len(times)), len(times) - 1)
        p95 = times[idx95] * 1e6
        print(f"{algo:<6} {P:>5} {k:>4} {msg_size:>8} {d:>5.1f}  "
              f"{med:>12.1f} {p95:>12.1f} {len(times):>4}")

    return groups


def main():
    if len(sys.argv) < 2:
        print("Usage: parse_results.py <raw_dir> [output.csv]")
        sys.exit(1)

    raw_dir = sys.argv[1]
    output_csv = sys.argv[2] if len(sys.argv) > 2 else None

    rows = load_all_csvs(raw_dir)
    if not rows:
        print(f"No CSV data found in {raw_dir}")
        sys.exit(1)

    print(f"Loaded {len(rows)} rows from {raw_dir}\n")
    summarise(rows)

    if output_csv:
        with open(output_csv, "w", newline="") as f:
            writer = csv.DictWriter(
                f, fieldnames=["algo", "P", "k", "msg_size", "d", "rep", "time_sec"]
            )
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nAll rows written to {output_csv}")


if __name__ == "__main__":
    main()
