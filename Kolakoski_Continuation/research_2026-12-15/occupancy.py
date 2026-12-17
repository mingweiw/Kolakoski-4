#!/usr/bin/env python3
"""Descriptive finite occupancy comparisons, with rational bounds for rounding."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path

from verify import read, table

DATA = Path(__file__).resolve().parent / "data"
SCALE = 10**12
# Consecutive alternating partial sums bracket exp(-1).
UP = sum(F((-1)**i, factorial(i)) for i in range(61))
LOW = UP-F(1, factorial(61))
HEADER = ("N,experiment,cells,mean_up,second_factorial_up,third_factorial_up,"
          "fourth_factorial_up,tv_poisson_up,tv_site_shifted_up,nested_tv_up")


def rational_row(n, name, counts, nested=None):
    assert counts and counts[-1] and min(counts) >= 0
    cells = sum(counts)
    moments = [F(sum(c*factorial(j)//factorial(j-k) for j, c in enumerate(counts) if j >= k), cells)
               for k in range(1, 5)]
    if name != "unmarked":
        assert moments[0] == 1
    # TV is the sum of the positive differences on the finite support.
    # The comparison for physical sites uses j P(Poisson(1)=j).
    def distance(x, sites):
        y = F(0)
        for j, c in enumerate(counts):
            a = F(c, cells)
            b = x/factorial(j)
            if sites:
                a *= j/moments[0]
                b *= j
            y += max(0, a-b)
        return y
    values = list(moments)
    for sample in (False, True):
        lo, hi = distance(UP, sample), distance(LOW, sample)
        assert 0 <= lo <= hi <= 1 and (hi-lo)*SCALE < 1
        values.append(hi)
    if nested is not None:
        diff = defaultdict(int)
        for r in nested:
            diff[r["local"]] += r["sites"]-r["addresses"]
        assert sum(diff.values()) == 0
        values.append(F(sum(abs(d) for d in diff.values()), 2*cells))
    result = [n, name, cells]+[ceil(v*SCALE) for v in values]
    if nested is None:
        result.append("")
    return ",".join(map(str, result))


def generate():
    g = table(DATA / "global.csv")
    a = table(DATA / "aligned.csv")
    t = table(DATA / "types.csv")
    nested = defaultdict(list)
    for r in read(DATA / "nested.csv"):
        nested[r["N"]].append(r)
    lines = [HEADER]
    for n, r in g.items():
        lines.append(rational_row(n, "full", r["histogram"], nested.get(n)))
        if n in a:
            h = a[n]["site_histogram"]
            assert all(c%j == 0 for j, c in enumerate(h, 1))
            v = [c//j for j, c in enumerate(h, 1)]
            v.insert(0, r["sites"]-sum(v))
            lines.append(rational_row(n, "aligned", v))
        if n in t:
            counts = t[n]["complete_histogram"]
            assert sum(counts) == 2**(n+1)
            assert sum(i*c for i, c in enumerate(counts)) == r["complete_driver"]
            lines.append(rational_row(n, "unmarked", counts))
    print(f"Compared {len(lines)-1} finite histograms through global N={max(g)}")
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = generate()
    dest = DATA / "occupancy.csv"
    if args.write:
        dest.write_text(result)
    else:
        assert dest.read_text() == result
