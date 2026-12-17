#!/usr/bin/env python3
"""Certified entropies from two independent length histograms, see mixture.md."""
import argparse
import csv
import gzip
from fractions import Fraction as F
from math import ceil, floor

from verify_complexity import DATA, compare, rows
from verify_dilation import logs

ACC = 10**20
GRID = 10**15
B = 1 << 10


def log_pair(x):
    lo, hi = logs(x)
    return floor(ACC*lo), ceil(ACC*hi)


LN2 = log_pair(2)
LN6 = log_pair(6)
LNQ = log_pair(F(3, 2))


class LogTable:
    def __init__(self, limit):
        self.grid = [log_pair(F(i, B)) for i in range(B, 2*B)]
        self.limit = limit
        self.bits = limit.bit_length()
        assert max(b-a for a, b in self.grid) <= 2
        assert LN2[1]-LN2[0] <= 2
        # log(1+x) from below at degree 6. The remainder is at most x^7/7.
        self.error = 2*(1+self.bits)+1+ceil(F(ACC, 7*B**7))

    def lower(self, n):
        assert 1 <= n <= self.limit
        b = n.bit_length()-1
        i, r = divmod(n*B, 1 << b)
        ans = b*LN2[0]+self.grid[i-B][0]
        if not r:
            return ans
        a = i << b
        # 60*x - 30*x^2 + 20*x^3 - 15*x^4 + 12*x^5 - 10*x^6
        # with x=r/a, and a common denominator.
        a2 = a*a
        a3 = a2*a
        y = r*(60*a2*a3+r*(-30*a2*a2+r*(20*a3+r*(-15*a2+r*(12*a-10*r)))))
        return ans+ACC*y//(60*a3*a3)

    def confirm(self):
        for n in (*range(1, 64), 1025, 2047, 4095, self.limit-1, self.limit):
            if 1 <= n <= self.limit:
                lb = self.lower(n)
                ref = log_pair(n)
                assert lb <= ref[0] <= ref[1] <= lb+self.error


def bounds(s, mass, width, h, padded=False):
    # All input logarithms are bounded in units of 1/ACC.
    lo = F(s, mass)-h*LNQ[1]
    hi = F(s, mass)+width-h*LNQ[0]
    if padded:
        lo -= LN6[1]
        hi -= LN6[0]
    assert lo <= hi
    return max(F(0), lo/ACC), hi/ACC


def get_tables(data):
    seed = list(rows(data/"seed_levels.csv"))
    strong = list(rows(data/"strong_levels.csv"))
    top = max(int(seed[-1]["maximum"]), int(strong[-1]["maximum"])+4)
    table = LogTable(top)
    table.confirm()
    total = mass = 0
    with gzip.open(data/"seed_hist.csv.gz", "rt") as stream:
        rd = csv.reader(stream)
        assert next(rd) == ["h", "length", "pairs"]
        mass = 1
        fair = [(F(0), F(0))]
        for h, rec in enumerate(seed, 1):
            for _ in range(int(rec["distinct_lengths"])):
                lev, n, c = map(int, next(rd))
                assert h == lev and n >= 2 and c > 0
                total += c*n*table.lower(n)
                mass += c*n
            assert mass == 3**h
            fair.append(bounds(total, mass, table.error, h))
        assert next(rd, None) is None
    padded = []
    with gzip.open(data/"strong_hist.csv.gz", "rt") as stream:
        rd = csv.reader(stream)
        assert next(rd) == ["j", "length", "words"]
        for h, rec in enumerate(strong):
            total = mass = 0
            for _ in range(int(rec["distinct_lengths"])):
                lev, n, c = map(int, next(rd))
                assert h == lev and n >= 2 and c > 0
                t = n+4
                total += c*t*table.lower(t)
                mass += c*t
            assert mass == 12*3**h
            padded.append(bounds(total, mass, table.error, h, True))
        assert next(rd, None) is None
    return fair, padded


def diff(a, b):
    return a[0]-b[1], a[1]-b[0]


def rounded(a):
    assert a[0] <= a[1] and a[1] >= 0
    return [max(0, floor(a[0]*GRID)), ceil(a[1]*GRID)]


def compute(data):
    fair, pad = get_tables(data)
    regular = {int(r["h"]): r for r in rows(data/"regular.csv")}
    rows_out = []
    initial = F(0), F(0)
    gap = last_increment = None
    delayed = initial
    for h in range(len(pad)):
        delayed = tuple((a+2*b)/3 for a, b in zip(fair[h], delayed))
        now_gap = diff(delayed, pad[h])
        assert now_gap[1] >= 0
        assert now_gap[1] < F(LN6[0]+2*LNQ[0], ACC)
        if gap is not None:
            assert now_gap[1] >= gap[0]
        gap = now_gap
        if h in regular:
            r = regular[h]
            assert F(int(r["KL_lower_x1e12"]), 10**12) <= fair[h][0]
            assert fair[h][1] <= F(int(r["KL_upper_x1e12"]), 10**12)
        if h == len(pad)-1:
            inc = [""]*6
        else:
            a = diff(fair[h+1], fair[h])
            b = diff(pad[h+1], pad[h])
            if last_increment is not None:
                assert last_increment[0] >= a[1], (h, last_increment, a)
            if h == 0:
                # The first two exact ordinary increments coincide.
                last_increment = None
            else:
                last_increment = a
            c = diff(diff(tuple((x+2*y)/3 for x, y in zip(fair[h+1], delayed)),
                          pad[h+1]), now_gap)
            assert c[0] > 0, (h, c)
            inc = rounded(a)+rounded(b)+rounded(c)
        rows_out.append([h, *rounded(fair[h]), *rounded(pad[h]), *rounded(now_gap), *inc])
    print("First", *rows_out[0])
    print("Last two", *rows_out[-2], "\n        ", *rows_out[-1])
    return rows_out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    hdr = "h,"+",".join(f"{s}_{e}_x1e15" for s in
                       ("fair", "pad", "loss", "fair_increment", "pad_increment", "loss_increment")
                       for e in ("lo", "hi"))
    compare(DATA/"mixture.csv", hdr, compute(DATA), options.write)
