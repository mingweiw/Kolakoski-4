#!/usr/bin/env python3
"""Finite implications of the energy certificate, including three-step losses."""
import argparse
import csv
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

from verify_returns import expand

DATA = Path(__file__).resolve().parent/"data"
SCALE = 10**15


def rows(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


def graph_checks(gamma, cond):
    # The full gap at 14 uses the separate power bounds in verify_phase.py.
    assert 1 < gamma <= Q(7,5) and 1 <= cond < Q(5006,1000)
    assert gamma**103 < 2**50
    A = Q(31,3)*cond/(gamma-1)
    assert A < 130
    for threshold, first, higher in [(8,53,96), (9,60,113), (12,80,161)]:
        for h in range(14,first+1):
            r = gamma**(h-14)
            assert Q(500,43)*cond*r + A*(r-1) < 10**threshold
        for h in range(1,higher+1):
            j = 3**h//2**h
            assert 1 <= j <= 2**(h-1)
            k = h - (j.bit_length()-1)
            assert A*(gamma**k-1) < 10**threshold
    print("Spectral lower bounds > 10^(-8,-9,-12) through 53,60,80 at rank one "
          "and 96,113,161 at floor((3/2)^h)")


def losses():
    for code, digits in (("1122","22"), ("2221","112212"), ("1211","12")):
        a, *phases = map(int, code)
        assert expand((a,), phases)[0] == tuple(map(int, digits))
    source = next(x for x in rows("growth.csv") if x["h"] == "33")
    lo, hi = (int(source[k+"_x1e15"]) for k in ("lower","upper"))
    assert (lo,hi) == (1499984389662743,1500015600271525)
    assert Q(5*lo,7*hi) > Q(71427,100000)
    vals = {}
    for x in rows("phase_certificate.csv")+rows("observed.csv"):
        h = int(x.get("m", x.get("N")))
        # One upward rounding per occupied length at scale 2^30.
        r, m = (int(x[k]) for k in ("rounded","maximum_length"))
        unit = (1 << 30)*3**h
        pair = Q(r-m,unit), Q(r,unit)
        if h in vals:
            assert vals[h] == pair
        vals[h] = pair
    assert sorted(vals) == list(range(1,max(vals)+1)) and max(vals)>=31
    lines = ["h,drop_lo_x1e15,drop_hi_x1e15,scaled_lo_x1e15,scaled_hi_x1e15"]
    for h in range(1,max(vals)-2):
        a, b = vals[h]
        c, d = vals[h+3]
        assert d < a
        l, u = SCALE*(a-d), SCALE*(b-c)
        q = Q(3,2)**h
        assert floor(l) > 0
        lines.append(f"{h},{floor(l)},{ceil(u)},{floor(l*q)},{ceil(u*q)}")
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = losses()
    path = DATA/"phase_losses.csv"
    if args.write:
        path.write_text(result)
    assert path.read_text() == result
    print("Three-step canonical losses and rescaled losses verified through h =",
          len(result.splitlines())-1)
