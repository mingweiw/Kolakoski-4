#!/usr/bin/env python3
"""Assemble global, aligned and nested raw CSVs and recompute the summary."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from verify import HERE, read, size, table


def collect(raw, data, letter, name, stop):
    header = None
    lines = []
    for n in range(2, stop + 1):
        path = raw / f"{letter}{n}.csv"
        with path.open() as f:
            fields = f.readline()
            rows = f.readlines()
        if header is None:
            header = fields
        if not header or header != fields or not rows or any(not r.startswith(f"{n},") for r in rows):
            raise ValueError(f"missing or inconsistent data in {path}")
        lines.extend(rows)
    (data / name).write_text(header + "".join(lines))


def frac(a, b):
    return format(a / b, ".12f")


def summarize(data):
    g, a = table(data / "global.csv"), table(data / "aligned.csv")
    z = defaultdict(list)
    for row in read(data / "nested.csv"):
        z[row["N"]].append(row)
    with (data / "summary.csv").open("w", newline="") as output:
        out = csv.writer(output, lineterminator="\n")
        out.writerow(["N", "k", "D_N", "threshold", "global_mean", "global_distinct_fraction", "max_global",
                      "aligned_pass", "aligned_min_pass", "aligned_distinct", "aligned_min_distinct",
                      "aligned_max_mean", "max_aligned", "canonical_unique", "actual_unique", "canonical_pass",
                      "actual_pass", "score_unique", "score_pass", "max_nested"])
        for n in range(2, max(max(g), max(a), max(z)) + 1):
            k = n // 2
            d, b = size(n), size(k)
            threshold = 9**k // 8**k
            row = [n, k, d, threshold]
            if n in g:
                r = g[n]
                row.extend([frac(r["collision_numerator"], d), frac(r["distinct"], d), r["max_n"]])
            else:
                row.extend([""] * 3)
            if n in a:
                r = a[n]
                total = sum(v // i for i, v in enumerate(r["site_histogram"], 1))
                row.extend([frac(r["good_sites"], d), frac(r["min_good_per_block"], b),
                            frac(total, d), frac(r["min_distinct"], b),
                            frac(r["max_collision_numerator"], b), r["max_m"]])
            else:
                row.extend([""] * 6)
            if n in z:
                def fraction(bound, field="addresses", present=False):
                    return frac(sum(r[field] for r in z[n]
                                    if r["local"] <= bound and (not present or r["global"] > 0)), d)
                row.extend([fraction(1), fraction(1, "sites"), fraction(threshold), fraction(threshold, "sites"),
                            fraction(1, present=True), fraction(threshold, present=True),
                            max(r["local"] for r in z[n])])
            else:
                row.extend([""] * 7)
            out.writerow(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, help="directory of gN.csv, aN.csv and zN.csv")
    parser.add_argument("--maxima", type=int, nargs=3, metavar=("GLOBAL", "ALIGNED", "NESTED"))
    parser.add_argument("--data", type=Path, default=HERE / "data")
    args = parser.parse_args()
    if bool(args.raw) != bool(args.maxima):
        parser.error("use --raw and --maxima together, or neither to regenerate just the summary")
    if args.raw:
        args.data.mkdir(parents=True, exist_ok=True)
        for prefix, name, stop in zip("gaz", ("global.csv", "aligned.csv", "nested.csv"), args.maxima):
            if stop < 2:
                parser.error("all maxima must be at least 2")
            collect(args.raw, args.data, prefix, name, stop)
    summarize(args.data)


if __name__ == "__main__":
    main()
