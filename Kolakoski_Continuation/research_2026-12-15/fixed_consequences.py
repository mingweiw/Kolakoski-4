#!/usr/bin/env python3
"""Integer and rational consequences of completed prefix searches.

First verify the range coverage, histograms and witnesses with
verify_bound.py and the length-based inputs with slope_consequences.py.
"""
import argparse
import csv
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
S = F(3, 2)
ROUND = 10**15
FIELDS = ("mode,h,driver_depth,q,toll,base_h,base_q,roots,visits,positive,max_charge,longest,"
          "length_loss,complete_error_xq,boundary_error_ceil,freq_lo_x1e15,freq_hi_x1e15,"
          "refined_lo_x1e15,refined_hi_x1e15,m,seed2_lower,phase_upper_x1e15")


def read(name):
    with (DATA / name).open() as stream:
        yield from csv.DictReader(stream)


def refined(h, q, toll, stack):
    """Small-root test for asymptotic imbalance, in units 1/ROUND."""
    def sufficient(i):
        x = F(i, ROUND)
        a = S-x/2
        if stack:
            return (q*x*((3+x)*a**h-2) >= toll*(1+x))
        return q*x*a**h >= toll

    lo, hi = 0, ceil(F(ROUND, q))
    if not sufficient(hi):
        return hi
    while hi-lo > 1:
        mid = (hi+lo)//2
        if sufficient(mid):
            hi = mid
        else:
            lo = mid
    assert not sufficient(lo) and sufficient(hi)
    return hi


def analyze(path, m=160):
    stack = "stack" in path.stem
    charged = path.stem.startswith("fixed_")
    mode = ("stack" if stack else "final") + ("_fixed" if charged else "_length")
    root = visits = positive = peak = last = 0
    parms = set()
    for r in read(path.name):
        parms.add(tuple(map(int, (r["h"], r["driver_depth"], r["q"], r.get("toll", 0)))))
        assert root == int(r["begin"]) < int(r["end"])
        root = int(r["end"])
        visits += int(r["visits"])
        positive += int(r["positive"])
        peak = max(peak, int(r["max_charge"]))
        last = max(last, int(r["longest"]))
    assert len(parms) == 1
    h, d, q, toll = parms.pop()
    assert 1 <= h <= 38 and q >= 240 and root == 2**(h-int(not stack))
    assert bool(toll) == charged
    base_h = 12 if h <= 12 else 28
    source = next(r for r in read("slope_summary.csv") if int(r["h"]) == base_h)
    q0 = int(source["q"])
    base_peak = int(source["max_charge"])
    base_error = F(int(source["interval_error_xq"]), q0)
    assert q0 >= 240 and 3*q0 > h+1
    rate = S-F(1, 2*q0)
    errors = [F(0)]
    for i in range(h):
        errors.append(rate*errors[-1]+base_error/2)
    if charged:
        gain = sum(rate**i for i in range(h+1)) if stack else rate**h
        assert 0 < toll <= gain
        loss = ceil(sum(errors) if stack else errors[-1])
        imbalance = min(F(1, q), F(refined(h, q, toll, stack), ROUND))
    else:
        loss = 0
        imbalance = F(1, q)
    error = peak + loss
    margins = {int(t["h"]): tuple(int(t[i]) for i in ("prefix_bound", "max_excess", "max_length"))
               for t in read("tile_bounds.csv")}
    seed = {int(r["m"]): int(r["minimum_seed2"]) for r in read("phase_certificate.csv")}
    if stack:
        gap = min([2**(h+1)] + [2**(h+1-k)*v[2] for k, v in margins.items() if k <= h+1])
        boundary = ceil(min(gap, F(gap, q0)+base_error))
        proof = ["", "", ""]
    else:
        j = min(h, max(margins))
        margin, peak_tile, _ = margins[j]
        boundary = 2*(margin + (2**(h-j)-1)*peak_tile)
        # Use the original full-tile bound at all heights >= base_h,
        # and the new one when its additive cost is advantageous.
        start = max(seed)
        n = seed[start]
        assert base_h <= start <= m
        for k in range(start, m):
            rates = [rate*n-F(base_peak, 2*q0)]
            if k in margins:
                rates.append((3*n-margins[k][1])*F(1, 2))
            if k >= h:
                rates.append((S-F(1, 2*q))*n-F(error, 2*q))
            n = ceil(max(rates))
            assert 1 <= n <= 2**(k+1)
        upper_a = (1+(2*error+error**2)/S**m)/q**2
        proof = [m, n, ceil(ROUND*F(95, 32)*upper_a*S**m/n)]
    out = [mode,h,d,q,toll,base_h,q0,root,visits,positive,peak,last,loss,error,boundary]
    for radius2 in (F(1, q), imbalance):
        out.extend((floor(ROUND*(1-radius2)/2), ceil(ROUND*(1+radius2)/2)))
    out.extend(proof)
    print(f"{mode} h={h}  Q={q}  toll={toll}  error={error}/{q}  boundary={boundary} "
          f" refined frequency upper {out[18]}/{ROUND}" +
          ("" if stack else f"  conditional phase upper {proof[2]}/{ROUND}"))
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    tables = sorted([p for prefix in ("stack", "fixed_stack", "fixed_bound")
                     for p in DATA.glob(prefix+"[0-9]*.csv") if p.stem[len(prefix):].isdigit()])
    assert tables
    text = "\n".join([FIELDS] + [",".join(map(str, analyze(p))) for p in tables]) + "\n"
    target = DATA / "fixed_summary.csv"
    if args.write:
        target.write_text(text)
    else:
        assert target.read_text() == text
