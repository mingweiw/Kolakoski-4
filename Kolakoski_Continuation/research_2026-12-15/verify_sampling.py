#!/usr/bin/env python3
"""Canonical independent-window benchmark with outward integer rounding."""
import argparse
from fractions import Fraction as F
from math import comb, isqrt

from verify_complexity import DATA, rows, compare, log_bounds
from verify_renyi import spectrum, hinges
from verify_prediction import D

HEAD = ("word,length,windows,smooth,chains,min_weight,missing,expected_missing_down_x1e6,"
        "tv_down_x1e15,expected_tv_down_x1e15,missing_tail_log10_bound,"
        "disjoint_pairs,incompatible_log2_bound,far_log2_bound,tv_separation_down_x1e12")
UNIT = 10**300


def one_minus_power(x, y, k, up):
    """Directed bound on (1-x/y)^k, scaled by UNIT."""
    def div(u, v):
        return (u+int(up)*(v-1))//v
    a = div((y-x)*UNIT, y)
    result = UNIT
    while k:
        if k & 1:
            result = div(result*a, UNIT)
        a = div(a*a, UNIT)
        k //= 2
    return result


def values(m, w, up):
    # Window probability is w/D. The return values are probabilities
    # multiplied by UNIT for one cell. Only the powers are rounded.
    k = m*w//D
    assert k <= 500
    missing = one_minus_power(w, D, m, up)
    prob = one_minus_power(w, D, m-1-k, up)
    # p(1-p) Pr(Bin(m-1,p) = floor(mp))
    variation = F(w*(D-w)*comb(m-1, k)*w**k*prob, D**(k+2))
    return missing, variation


def small():
    trials = 0
    for d in range(2, 13):
        for w in range(1, d):
            p = F(w, d)
            for m in range(1, 17):
                raw = sum(comb(m, j)*p**j*(1-p)**(m-j)*abs(F(j, m)-p) for j in range(m+1))/2
                k = int(m*p)
                formula = p*(1-p)*comb(m-1, k)*p**k*(1-p)**(m-1-k)
                assert formula == raw
                assert (one_minus_power(w, d, m, False) <= UNIT*(1-p)**m
                        <= one_minus_power(w, d, m, True))
                trials += 1
    # P(Poisson(8)=8) < 1/6, using a finite sum for exp(8).
    term = total = F(1)
    for j in range(1, 17):
        term = term*8/j
        total += term
        if j == 8:
            mode = term
    assert 6*mode < total
    assert log_bounds(F(10), 130)[1] < F(2303, 1000)
    assert log_bounds(F(2))[1] < F(694, 1000)
    print(f"Binomial identities at {trials} rational parameters, Poisson bound OK")


def report(write):
    out = []
    selected = {500000, 600000, 668428, 668429, 700000, 800000, 900000, 1000000, 1001871}
    query = sorted(selected)
    strong = hinges("strong", query, 3)
    single = hinges("single", query, 3)
    groups = {int(x["n"])+1: int(x["chains_at_n_plus_1"]) for x in rows(DATA/"prediction.csv")}
    samples = {(int(x["length"]), x["word"]): x for x in rows(DATA/"window_samples.csv")}
    for n in query:
        s = spectrum(n, strong[n], single[n])
        m = D+1-n
        p = sum(s.values())
        weights = {(2-e)*3**(33-h): count for (h, e), count in s.items()}
        assert sum(w*c for w, c in weights.items()) == D
        assert sum(weights.values()) == p
        assert m*min(weights) >= 8*D
        lo, hi = [], []
        for up in (False, True):
            missing = tv = 0
            for w, c in weights.items():
                a, b = values(m, w, up)
                missing += c*a
                tv += c*b
            (hi if up else lo).extend((F(missing, UNIT), tv/UNIT))
        assert int(lo[0]*10**6) == int(hi[0]*10**6)
        assert int(lo[1]*10**15) == int(hi[1]*10**15)
        l = (p-groups[n])//2
        # Poisson conditioning costs at most 8 sqrt(m) < 2^30.
        assert 8*(isqrt(m)+1) < 2**30
        for name in "WK":
            x = samples[n, name]
            assert p == int(x["smooth"]) and m == int(x["windows"])
            a = int(x["missing"])
            if a == 0:
                loss = lo[0]
            elif a > hi[0]:
                loss = (a-hi[0])**2/(2*a)
            else:
                # Markov on z^U with z=1/512.
                assert a == 1
                loss = F(511, 512)*lo[0]-9*F(694, 1000)
            tv = int(x["tv_x1e15"])
            tail = int(loss*1000/2303)
            line = (name, n, m, p, groups[n], min(weights), a, int(lo[0]*10**6), tv,
                    int(lo[1]*10**15), tail, l, l-30, l//8-30, 10**12*l//(8*m))
            out.append(line)
            if name == "W":
                print(n, a, line[7]/1e6, tail, tv/1e15, line[9]/1e15, line[12:])
    compare(DATA/"window_sampling.csv", HEAD, out, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    small()
    report(args.write)
