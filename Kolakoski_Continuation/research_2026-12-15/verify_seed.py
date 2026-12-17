#!/usr/bin/env python3
"""Reconstruct the short-tile counts and check the two stabilized tails."""
import argparse
import csv
import gzip
from array import array
from collections import Counter
from fractions import Fraction as F
from math import ceil

from verify_complexity import DATA, compare, extend, rows

SCALE = 10**12
WORK = 10**18


def literal(k):
    words = [bytes([2])]
    out = []
    for _ in range(k):
        words = [extend(w, c) for w in words for c in (1, 2)]
        out.append(Counter(map(len, words[::2])))
    return out


def load_hist(data, direct):
    exact = literal(direct)
    levels = list(rows(data/"seed_levels.csv"))
    assert len(levels) >= direct >= 7
    assert min(exact[6]) == 10
    # The lower bound for the following height certifies stabilization.
    m = int(levels[-1]["minimum"])
    last = len(levels)
    cap = 4*m//3-1
    for r in rows(data/"slope_summary.csv"):
        h, q, peak = (int(r[k]) for k in ("h", "q", "max_charge"))
        if h <= last:
            cap = max(cap, -((peak-(3*q-1)*m)//(2*q))-1)
    canon = {int(x["h"]): int(x["canonical_squares"]) for x in rows(data/"moments31.csv")}
    checked = {int(x["m"]): (int(x["minimum_seed2"]), int(x["maximum_length"]))
               for x in rows(data/"phase_certificate.csv")}
    freq = array("Q", [0])*max(cap+1, int(levels[-1]["maximum"])+1)
    freq[1] = 1
    squares = mass = total = 1
    stats = []
    prev = None
    with gzip.open(data/"seed_hist.csv.gz", "rt") as f:
        stream = csv.reader(f)
        assert next(stream) == ["h", "length", "pairs"]
        for h, r in enumerate(levels, 1):
            assert int(r["h"]) == h
            width = int(r["distinct_lengths"])
            s0 = s1 = s2 = n = first = 0
            inv = sq = 0
            at_half, at_q, threshold = 0, 0, None
            qh = 3**h
            den = 1 << h
            for _ in range(width):
                j, m, c = map(int, next(stream))
                assert j == h and m > n and c > 0
                if not n:
                    first = m
                n = m
                freq[n] += c
                s0 += c
                s1 += c*n
                s2 += c*n*n
                # Keep an integer lower sum, with less than one unit
                # error per length. Normalize at the end of the row.
                inv += (c*WORK)//n
                sq += (c*WORK)//(n*n)
                if 2*n*den >= qh:
                    at_half += c
                if n*den >= qh:
                    at_q += c
                if threshold is None and 24*s1 >= 13*qh:
                    assert 24*(s1-c*n) < 13*qh
                    threshold = n
                if h <= direct:
                    assert exact[h-1].pop(n) == c
            assert first == int(r["minimum"]) and n == int(r["maximum"])
            assert s0 == int(r["pairs"]) == 1 << (h-1)
            assert s1 == int(r["mass"]) == 2*3**(h-1)
            assert s2 == int(r["squares"])
            assert h not in checked or checked[h] == (first, n)
            if h <= direct:
                assert not exact[h-1]
            total += s0
            mass += s1
            squares += s2
            assert total == den and mass == qh
            assert h not in canon or squares == canon[h]
            z = F(qh, den)
            lo = F(inv, s0*WORK)*z
            hi = F(inv+width, s0*WORK)*z
            lo2 = F(sq, s0*WORK)*z*z
            hi2 = F(sq+width, s0*WORK)*z*z
            if prev:
                assert hi >= prev[0] and hi2 >= prev[1]
            prev = lo, lo2
            assert threshold and 12*threshold*den >= 13*qh
            stats.append([h, at_half, at_q, threshold, ceil(SCALE*threshold/z),
                          int(SCALE*lo), ceil(SCALE*hi),
                          int(SCALE*lo2), ceil(SCALE*hi2)])
        assert next(stream, None) is None
    return freq, cap, stats


def compare_counts(data, freq, cap):
    strong = array("Q", [0])*(cap+1)
    strong[0] = 1
    # This range is exact even with just the no-triples estimate.
    last = list(rows(data/"strong_levels.csv"))[-1]
    assert cap <= int(last["minimum"])*4//3+1
    with gzip.open(data/"strong_hist.csv.gz", "rt") as f:
        reader = csv.reader(f)
        assert next(reader) == ["j", "length", "words"]
        for _, l, cnt in reader:
            n = int(l)
            if n <= cap:
                strong[n] += int(cnt)
    samples = set(range(1, 129)) | {cap}
    for k in range(len(str(cap))):
        samples.update(j*10**k for j in range(1, 10))
    samples.update(2**k for k in range(cap.bit_length()))
    p, slope, u, v = 2, 2, 0, 0
    out = []
    for n in range(1, cap+1):
        u += freq[n]
        v += n*freq[n]
        assert n*u <= 1024*p and p <= 4*n*u
        assert n*u <= 4*v and v <= n*u
        assert u <= 32*(slope+strong[n]) <= 128*u
        if n in samples:
            out.append([n, u, v, p, slope, freq[n]])
        p += slope
        slope += strong[n]
    print(f"Compared both tails with smooth complexity at every length 1..{cap}")
    print("Last record", *out[-1])
    return out


def run(data, direct, write):
    freq, cap, stats = load_hist(data, direct)
    print(f"Literal trees to {direct}, seed-2 histograms to {len(stats)}, inverse moments at scale 10^12")
    print("Last moments", *stats[-1])
    compare(data/"seed_moments.csv",
            "h,at_least_half,at_least_mean,threshold_length,t_upper_x1e12,"
            "inv_lo_x1e12,inv_hi_x1e12,inv2_lo_x1e12,inv2_hi_x1e12",
            stats, write)
    compare(data/"short_counts.csv", "n,U,V,smooth,right_special,pairs_of_length_n",
            compare_counts(data, freq, cap), write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=int, default=10)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--data", type=type(DATA), default=DATA)
    opt = parser.parse_args()
    run(opt.data, opt.direct, opt.write)
