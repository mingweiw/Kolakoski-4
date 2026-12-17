#!/usr/bin/env python3
"""Finite checks for plain_clocks.md. Also decomposes the dyadic square sums."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import groupby

from dyadic import HEADER
from phase_coverage import generators
from verify_complexity import DATA, compare
from verify_coverage import integers, word_and_integral

HEAD = ("N,height,ones,twos,ones_square,twos_square,cross,"
        "raw_chi_up_x1e15,ones_chi_up_x1e15,twos_chi_up_x1e15")


def split_rows():
    for row in integers(DATA/"dyadic.csv", HEADER):
        n, h, t, s = row[:4]
        raw, weighted, joint = row[7], row[8], row[14]
        counts = (2*t-s, s-t)
        y, rest = divmod(weighted-2*raw+joint, 3)
        x = joint-y
        cross, odd = divmod(raw-joint, 2)
        assert rest == odd == 0 and 0 <= cross and cross**2 <= x*y
        assert x+4*y+4*cross == weighted and x+y+2*cross == raw
        assert all(i%2 == k%2 and i <= k*k for i,k in zip((x,y), counts))
        def upper(square, size):
            top = (1 << h)*square-size**2
            assert top >= 0 and size > 0
            return -((-10**15 * top)//size**2)
        yield (n, h, *counts, x, y, cross,
               upper(raw,t), upper(x,counts[0]), upper(y,counts[1]))


def labels(integral, t, h):
    # Read the iterates S^j(p) independently at every tested position p.
    for i in range(t):
        k = 0
        for j in range(h):
            k |= (1-i%2) << j
            i = integral[i]
        yield k


def literal(end, h):
    # S(t) <= 5t/3+1 by the absence of triples. Generate past S^h(end)
    # so all arguments needed to form the parity lists are available.
    for _ in range(h):
        end = (5*end)//3+1
    return word_and_integral(end+8)


def direct(t, h):
    w, s = literal(t+1,h)
    theta = list(labels(s, t, h))
    a = Counter((w[i]-1, theta[i]) for i in range(t))
    return (sum(a[0,v]**2 for v in range(1 << h)),
            sum(a[1,v]**2 for v in range(1 << h)),
            sum(a[0,v]*a[1,v] for v in range(1 << h)))


def transfers(h, end):
    k = 1 << h
    w, s = literal(end+2,h+1)
    ph = list(labels(s, s[end]+1, h))
    extended = list(labels(s, end+1, h+1))
    trans = generators(h)
    inv = [[None]*k for _ in range(2)]
    for c,perm in enumerate(trans):
        for v,p in enumerate(perm):
            inv[c][p] = v
    # H in unscaled coordinates. A digit a adds one to H_c at each of
    # its two possible c successors, and subtracts one at its own cell.
    f = Counter()
    out = Counter()
    auxiliary = Counter()
    peak = Counter()
    tested = 0
    for t in range(end):
        f[w[t]-1,extended[t]] += 1
        for i in range(s[t],s[t+1]):
            a,v = w[i]-1,ph[i]
            c = 1-a
            x = trans[a][v]
            assert ph[i+1] == x
            out[a,v] += 1
            auxiliary[a,v] -= 1
            auxiliary[c,x] += 1
            auxiliary[c,trans[c][x]] += 1
            for key in ((a,v),(c,x),(c,trans[c][x])):
                assert auxiliary[key] >= peak[key]-2
                peak[key] = max(peak[key],auxiliary[key])
        if t >= 100 and (t+1) % 53 and t != end-1:
            continue
        for c in (0,1):
            a = 1-c
            for v in range(k):
                tail = inv[c][v]
                left = inv[a][v]
                earlier = inv[a][tail]
                g = out[a,left]+out[a,earlier]-out[c,v]
                assert g == auxiliary[c,v]
                fv = f[0,c+2*v]+f[1,c+2*v]+f[1,c+2*tail]
                gv = f[1,a+2*left]+f[1,a+2*earlier]+f[0,c+2*tail]
                assert fv == out[c,v] and abs(gv-g) <= 2
                tested += 1
        if h == 0:
            x,y = out[0,0],out[1,0]
            assert x+y == s[t+1]
            assert 2*auxiliary[0,0] == x+y+3*(y-x)
            assert 2*auxiliary[1,0] == x+y-3*(y-x)
    return tested


def verify(extended, write):
    table = list(split_rows())
    compare(DATA/"plain_clocks.csv", HEAD, table, write)
    literal = 0
    for _,group in groupby(table, lambda row:row[0]):
        before = None
        for row in group:
            n, h, x, y, *data = row
            if before is not None:
                assert before[1] == h+1
                for low, high in zip(data[:3], before[4:7]):
                    assert low >= high
                assert all(a <= b for a,b in zip(data[3:],before[7:]))
            if n <= (13 if extended else 11) and h <= (8 if extended else 6):
                assert direct(x+y,h) == tuple(data[:3])
                literal += 1
            before = row
    tested = sum(transfers(j, 5000 if extended else 800)
                 for j in range(10 if extended else 8))
    for i in range(1001):
        r = Fraction(i,1000)
        a,b = (1-r/3)*(1-2*r/3), (1+r/3)*(1+2*r/3)
        assert 0 < a <= b and (b-a)/(b+a) == r/(1+2*r*r/9)
        assert i == 0 or (b-a)/(b+a) < r
    print(f"Checked {len(table)} decompositions, {literal} literal rows, {tested} transfers")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    verify(args.extended,args.write)
