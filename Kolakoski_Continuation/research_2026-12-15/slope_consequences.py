#!/usr/bin/env python3
"""Compute outward-rounded density endpoints and conditional phase thresholds.

The inputs are the full ranges from smooth_bound.cpp or bound_batch.cpp.
Run verify_bound.py as well for range identities and path checks.
"""
import argparse
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
S = F(3, 2)
FREQ = 10**15
PHASE = 10**12
FIELDS = ("h,driver_depth,q,phase_pairs,visits,positive,max_charge,longest,margin,"
          "interval_error_xq,freq_lo_x1e15,freq_hi_x1e15,upper_native_x1e15,"
          "m,min_length_seed2_lower,phase_upper_x1e12")


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def analyze(path, m=120):
    margins = {int(r["h"]): (int(r["prefix_bound"]), int(r["max_excess"]),
                               int(r["max_length"]))
               for r in rows(DATA / "tile_bounds.csv")}
    seed = {int(r["m"]): int(r["minimum_seed2"]) for r in rows(DATA / "phase_certificate.csv")}
    h = d = q = low = None
    frontier = visits = positive = peak = last = 0
    mass = squares = floor2 = maxlen = maxex = cuts = 0
    for r in rows(path):
        params = tuple(map(int, (r["h"], r["driver_depth"], r["q"], r.get("lower", 0))))
        if h is None:
            h, d, q, low = params
        assert (h, d, q, low) == params and q > 0
        i, j = int(r["begin"]), int(r["end"])
        assert i == frontier < j <= 2**(h-1)
        frontier = j
        visits += int(r["visits"])
        positive += int(r["positive"])
        peak = max(peak, int(r["max_charge"]))
        last = max(last, int(r["longest"]))
        if low:
            block, length, shortest, longest, mx, cut, y = (
                int(r[t]) for t in ("lower_margin", "half_mass", "min_length_seed2",
                                     "max_length", "max_excess", "cut_excess", "rounded"))
            assert 1 <= low <= h and h-low <= 9 and block == margins[low][0]
            assert 1 <= shortest <= longest <= 2**(h-low)*margins[low][2]
            assert 0 <= mx <= cut <= 2**(h-low)*margins[low][1]
            assert (shortest+1)*(j-i) <= length <= 2*longest*(j-i)
            assert 0 <= y <= length*2**30
            mass += length
            squares += y
            floor2 = min(floor2, shortest) if floor2 else shortest
            maxlen = max(maxlen, longest)
            maxex = max(maxex, mx)
            cuts = max(cuts, cut)
    assert h and frontier == 2**(h-1)
    if low:
        assert mass == 3**h
        if h in margins:
            assert (maxex, maxlen) == margins[h][1:]
        if h in seed:
            assert floor2 == seed[h]
        seed[h] = floor2
        margin = margins[low][0]+cuts
        print(f"h={h} lower table={low}, peak={maxex}, cut bound={cuts}, "
              f"lengths (seed 2)={floor2}..{maxlen}, "
              f"rounded variance <= {squares}/{mass*2**30}")
    else:
        margin = margins[h][0]

    # All m-tiles with m>=h are whole h-tile strings, with no boundary loss.
    eps, cost = F(1, q), F(peak, q)
    delta = eps/2
    lower = S-delta
    error = peak+2*q*margin
    # Exact floor of FREQ times the positive root of r^2-Lr-3*delta=0.
    a, b = lower.numerator, lower.denominator
    discriminant = a*a + 12*delta*b*b
    assert discriminant.denominator == 1
    root = (a*FREQ+isqrt(discriminant.numerator*FREQ**2))//(2*b)
    poly = lambda z: z*(z-lower)-3*delta
    assert poly(F(root, FREQ)) <= 0 < poly(F(root+1, FREQ))
    upper_native = root+int(poly(F(root, FREQ)) < 0)-FREQ
    assert upper_native < ceil((F(1, 2)+delta)*FREQ)
    assert 0 < 2*delta < 1

    # Iterate a lower length bound only. Any missing levels below h
    # can use the stored maximum discrepancy at the preceding level.
    start = max(seed)
    assert start <= m
    min2 = seed[start]
    for j in range(start, m):
        if j < h:
            min2 = ceil((3*min2-margins[j][1])/F(2))
        else:
            min2 = ceil(lower*min2-cost/2)
        assert min2 >= 1
    upper_A = eps**2+(2*eps*cost+cost**2)/S**m
    phase = F(95, 32)*upper_A*S**m/min2
    assert phase > 0 and 0 < min2 <= 2**m
    out = (h, d, q, frontier, visits, positive, peak, last, margin, error,
           floor((F(1, 2)-delta)*FREQ), ceil((F(1, 2)+delta)*FREQ),
           upper_native, m, min2, ceil(PHASE*phase))
    print(f"h={h}, Q={q}, M={peak}, longest={last}, B={margin}, "
          f"additive error {error}/{q}, native upper {upper_native}/{FREQ}, "
          f"conditional phase upper {out[-1]}/{PHASE}")
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    tables = sorted(p for p in DATA.glob("bound[0-9]*.csv") if "_" not in p.stem)
    assert tables
    tags = [analyze(p) for p in tables]
    assert len(set(row[0] for row in tags)) == len(tables)
    text = "\n".join([FIELDS]+[",".join(map(str, r)) for r in tags])+"\n"
    target = DATA / "slope_summary.csv"
    if args.write:
        target.write_text(text)
    else:
        assert target.read_text() == text
