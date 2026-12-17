#!/usr/bin/env python3
"""Rational bounds and literal prefix checks for raw_metric.md and raw_packing.md."""
from fractions import Fraction as F
from itertools import product

from verify_complexity import DATA, extend, rows, direct_counts
from verify_dilation import GL, GU, Q, UQ, logs


def endpoints():
    assert GL > F(270951129135, 10**11)
    strong, = (r for r in rows(DATA/"strong_levels.csv") if int(r["j"]) == 30)
    single, = (r for r in rows(DATA/"single_levels.csv") if int(r["j"]) == 30)
    l = (int(strong["minimum"])+4)/Q**31
    u = (int(strong["maximum"])+4)/Q**31
    v = (int(single["maximum"])+4)/Q**30
    assert (l, u, v) == (1001874/Q**31, 1272571/Q**31, 1129412/Q**30)
    assert 1 < l < u < v
    # a <= 2/v^gamma and b >= 6/l^gamma. Bound each side separately.
    assert logs(F(2))[1]-GL*logs(v)[0] < logs(F(16384, 10**6))[0]
    assert logs(F(6))[0]-GU*logs(l)[1] > logs(F(204004, 10**6))[1]
    assert GL*logs(v/u)[0] > logs(F(2))[1]
    assert 204004 > 12*16384
    print("Cluster interval reaches below 0.016384 and above 0.204004 when regular")
    for r in rows(DATA/"complexity_bounds.csv"):
        h, q = int(r["h"]), int(r["q"])
        chi = UQ-logs(1-F(1, 9*q*q))[0]/2
        scale = 10**15
        lo = int(logs(F(3))[0]*scale/chi)
        hi = int(r["exponent_upper_x1e15"])
        assert lo < hi
        if (h, q) == (28, 8192):
            assert lo > 2709511285000000 and hi < 2709511301000000
        print(f"Q={q} raw dimensions between {lo} and {hi} in units of 1e-15")


def common(x, y):
    return next(i for i, (a, b) in enumerate(zip(x, y)) if a != b)


def embedding(n):
    from verify_observations import word_and_integral
    sample = bytes(word_and_integral(220)[0])
    other = sample.index(sample[:3]+bytes([3-sample[3]]), 1)
    assert other < 100
    pairs = [(sample[:100], bytes(3-i for i in sample[:100])),
             (sample[:100], sample[other:other+100])]
    # Get one exact embedding for each word from individual h-tiles.
    found = {}
    total = next(c for k, (c, _, _) in enumerate(direct_counts(n)) if k == n)
    for h in range(15):
        for colors in product((1, 2), repeat=h):
            for seed in (1, 2):
                v = bytes([seed])
                for color in colors:
                    v = extend(v, color)
                for r in range(len(v)-n+1):
                    found.setdefault(v[r:r+n], ((seed,)+colors, r))
        if len(found) == total:
            break
    assert len(found) == total
    count = 0
    for w, (phases, r) in found.items():
        for x, y in pairs:
            size = common(x, y)
            for c in phases:
                size = 1+sum(x[:size])
                x, y = extend(x, c), extend(y, c)
                assert common(x, y) == size
            assert x[r:r+n] == y[r:r+n] == w
            assert common(x[r:], y[r:]) == size-r
            count += 1
    print(f"Checked {count} local embeddings for all {total} length-{n} prefixes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    endpoints()
    for length in range(1, 11):
        embedding(length)
