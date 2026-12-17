#!/usr/bin/env python3
"""Check the moment inequalities and the outward rounding of the conditional speed interval."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"
SCALE = 10**15


def table(stem):
    with (DATA / (stem+".csv")).open() as f:
        yield from csv.DictReader(f)


def test_moments(last):
    files = [int(p.stem[7:]) for p in DATA.glob("moments[0-9]*.csv")]
    n = max(files)
    second = [F(1)]
    for r in table(f"moments{n}"):
        h = int(r["h"])
        assert h == len(second)
        second.append(F((1 << h)*int(r["canonical_squares"]), 9**h))
    assert len(second) == n+1
    # Check every possible split with exponent 2 in the saved table.
    for h in range(2, n+1):
        for j in range(1, h):
            assert second[h] <= second[j]*second[h-j]
    print(f"All {n*(n-1)//2} splits agree for the uniform-cut second moments to h={n}")
    inverse = [F(1)]
    for h in range(1, last+1):
        lengths = [len(expand((a,), p+(1,))[0]) for a in (1, 2)
                   for p in product((1, 2), repeat=h-1)]
        assert len(lengths) == 1 << h and sum(lengths) == 3**h
        assert F((1 << h)*sum(l*l for l in lengths), 9**h) == second[h]
        inverse.append(F(3**h, 4**h)*sum(F(1, l) for l in lengths))
        for j in range(1, h):
            assert inverse[h] <= inverse[j]*inverse[h-j]
    print(f"Literal expansions and inverse moments passed through h={last}")


def floor_root(x):
    n = isqrt(x.numerator*SCALE*SCALE//x.denominator)
    assert F(n, SCALE)**2 <= x < F(n+1, SCALE)**2
    return n


def rounded():
    lines = ["h,q,speed_lo_x1e15,speed_hi_x1e15,twos_lo_if_limit_x1e15,twos_hi_if_limit_x1e15"]
    # The fixed stack bounds apply to the classical word. This calculation
    # must use the results for all smooth intervals.
    searches = [(int(r["h"]), int(r["q"])) for r in table("slope_summary")]
    searches += [(int(r["h"]), int(r["q"])) for r in table("fixed_summary")
                 if r["mode"] == "final_fixed"]
    for h, q in sorted(set(searches)):
        t = 1-F(1, 9*q*q)
        a, b = F(9, 4)*t, F(9, 4)/t
        lo = floor_root(a)
        hi = floor_root(b)
        if F(hi, SCALE)**2 < b:
            hi += 1
        assert F(hi-1, SCALE)**2 < b <= F(hi, SCALE)**2
        lines.append(",".join(map(str, (h, q, lo, hi, lo-SCALE, hi-SCALE))))
        print(f"Conditional growth at Q={q} lies in [{lo},{hi}] / {SCALE}")
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=int, default=10, choices=range(1, 15))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    test_moments(args.direct)
    result = rounded()
    outfile = DATA / "pressure.csv"
    if args.write:
        outfile.write_text(result)
    else:
        assert outfile.read_text() == result
