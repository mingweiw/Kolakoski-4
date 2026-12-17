#!/usr/bin/env python3
"""Check counts of windows in free lifts and exact arithmetic for the cycle tests."""
import argparse
from collections import Counter
from csv import DictReader
from fractions import Fraction as F
from itertools import product
from math import ceil, floor, gcd, lcm
from pathlib import Path
from verify_complexity import log_bounds


def window_checks(length, height):
    def integrate(word, first):
        return tuple(first if i % 2 == 0 else 3-first
                     for i,x in enumerate(word) for _ in range(x))

    alphabet = list(product((1,2), repeat=length))
    # The enumeration is valid even for words containing a triple.
    matrix = {}
    for v in alphabet:
        matrix[v] = Counter()
        for color in (1,2):
            w = integrate(v, color)
            matrix[v].update(w[j:j+length] for j in range(v[0]))
    cases = 0
    for v in alphabet:
        row = Counter([v])
        for h in range(1,height+1):
            expanded = Counter()
            for key, count in row.items():
                for state, multiplicity in matrix[key].items():
                    expanded[state] += count*multiplicity
            row = expanded
            direct = Counter()
            for choices in product((1,2), repeat=h):
                w, m = v, 1
                for i in choices:
                    m = sum(w[:m])
                    w = integrate(w, i)
                direct.update(w[j:j+length] for j in range(m))
            assert row == direct
            assert sum(row.values()) == 2*v[0]*3**(h-1)
            cases += 1
    return cases


def gaps(n):
    # Exhaust all periodic pairs of indicator sets, without assuming isolated ones.
    cases = 0
    for p in range(1,n+1):
        for q in range(1,n+1):
            common = lcm(p,q)
            for mask in range(1<<p):
                a = mask.bit_count()
                need = 0
                for i in range(common):
                    if (mask >> (i%p)) & 1:
                        need |= 1 << (i%q)
                b = need.bit_count()
                assert b*p >= a*q
                for m in (b, b+1):
                    if m<=q and m*p!=a*q:
                        assert (m*p-a*q)*max(p,q) >= p*q
                cases += 1
    return cases


def constants():
    data = Path(__file__).resolve().parent/"data"
    with (data/"growth.csv").open() as f:
        row = next(r for r in DictReader(f) if int(r["h"]) == 33)
    x,y = (F(int(row[k+"_x1e15"]),10**15) for k in ("lower","upper"))
    lo2, hi2 = log_bounds(F(2))
    lo3, hi3 = log_bounds(F(3))
    scale = 10**15
    # Round each logarithm outwards after the power-series estimate.
    def lower(u):
        return floor(scale*log_bounds(u)[0]/hi2)
    def upper(u):
        return ceil(scale*log_bounds(u)[1]/lo2)
    a,b = lower(x), upper(y)
    c,d = floor(scale*lo3/hi2), ceil(scale*hi3/lo2)
    assert 33313*(b-a) < scale
    assert 12294*(b-a)*d < a*scale
    print("Outward log2 enclosure times 10^15",a,b,"and log2(3)",c,d)
    print("Strict support gaps cover periods through", (scale-1)//(b-a),
          "at order one and", (a*scale-1)//(d*(b-a)), "at the canonical exponent")
    targets = {None, F(1,2), F(1,3), F(2,3), F(3,4), F(4,5), F(5,6)}
    first = {}
    for s in range(1,719):
        for p in range((a*s+scale-1)//scale,b*s//scale+1):
            assert x**s<=2**p<=y**s
            for key in targets:
                if key is None or (key*p).denominator == 1 and 2*key*p<=s:
                    first.setdefault(key,(s,p))
    assert first.pop(None)==(306,179)
    assert first.pop(F(3,4))==(718,420)
    assert set(first.values())=={(359,210)} and len(first)==5
    print("First (period,power of two) for rational excess", (306,179),
          "at 3/4", (718,420), "and at the other five tested values", (359,210))
    found = {}
    for s in range(1,507):
        for k in range(0,s//2+1):
            m = gcd(s,k)
            u,v = s//m,k//m
            # A rational realization R=3^(ju)/2^(jv) needs these inequalities.
            low = (a*s+u*d-v*scale-1)//(u*d-v*scale)
            high = b*s//(u*c-v*scale)
            for j in range(low,high+1):
                assert x**s <= F(3**(j*u),2**(j*v)) <= y**s
                found.setdefault(bool(k),(s,k,j*u,j*v))
    assert found == {False:(401,0,148,0),True:(506,210,253,105)}
    print("First (period,free steps,3-exponent,2-denominator exponent) for rational tau",
          found[False],found[True])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    ext = parser.parse_args().extended
    constants()
    print("Ordered symmetry patterns",gaps(11 if ext else 8))
    print("Window matrix comparisons",window_checks(6 if ext else 5,7 if ext else 4))
