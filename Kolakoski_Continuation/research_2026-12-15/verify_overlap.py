#!/usr/bin/env python3
"""Overlap at every height and exact conditional tests in small binary trees."""
import argparse
import csv
import gzip
from array import array
from collections import Counter
from fractions import Fraction as F
from math import isqrt

from verify_complexity import DATA, compare, extend, rows

SCALE = 10**12
ACC = 10**22


def finite(direct):
    # Lexicographic order. Each prefix of j bits has 2^(h-j) descendants.
    # The first bit chooses the seed. Use the first of the final color pair.
    levels = [[1]]
    words = [bytes([1]), bytes([2])]
    for h in range(1, direct+1):
        words = [extend(w, c) for w in words for c in (1, 2)]
        levels.append(list(map(len, words[::2])))
        assert sum(levels[-1]) == 3**h
    tests = 0
    for h in range(1, direct+1):
        for j in range(h):
            k = h-j
            lengths = sorted(levels[k])
            for i, root in enumerate(levels[j]):
                ext = sorted(levels[h][i << k:(i+1) << k])
                assert sum(ext) == root*3**k
                # Check each possible upward jump in the left CDF.
                left = right = t = 0
                for value in ext:
                    left += value
                    while t < len(lengths) and lengths[t] <= value:
                        right += lengths[t]
                        t += 1
                    assert left <= root*right
                    tests += 1
    print(f"Checked {tests} conditional CDF comparisons through h={direct}")
    return [Counter(row) for row in levels]


def compute(data, direct):
    literal = finite(direct)
    source = list(rows(data/"seed_levels.csv"))
    freq = array("Q", [0])*(max(int(r["maximum"]) for r in source)+1)
    freq[1] = 1
    moments = {int(r["h"]): r for r in rows(data/"moments31.csv")}
    result = []
    prev = F(1)
    prev_aff = SCALE
    with gzip.open(data/"seed_hist.csv.gz", "rt") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["h", "length", "pairs"]
        for h, ref in enumerate(source, 1):
            assert int(ref["h"]) == h
            width = int(ref["distinct_lengths"])
            for _ in range(width):
                j, n, c = map(int, next(reader))
                assert h == j and c > 0
                freq[n] += c
            below = mass = total = count = sq = aff = distinct = 0
            p, r = 2**h, 3**h
            denominator = p*r
            for n in range(1, int(ref["maximum"])+1):
                c = freq[n]
                if not c:
                    continue
                count += c
                total += n*c
                sq += n*n*c
                if n*p < r:
                    below += c
                    mass += n*c
                if h <= direct:
                    assert literal[h].pop(n) == c
                # Affinity = sum c*sqrt(n/(6^h)), one rounding per length.
                aff += isqrt((c*ACC)**2*n//denominator)
                distinct += 1
            assert h > direct or not literal[h]
            assert total == r and count == p
            overlap = F(mass, r)+F(p-below, p)
            assert 0 < overlap <= prev
            prev = overlap
            lo = aff*SCALE//ACC
            hi = ((aff+distinct)*SCALE+ACC-1)//ACC
            assert lo <= prev_aff and overlap <= F(lo, SCALE)
            assert F(hi, SCALE)**2 <= overlap*(2-overlap)+F(3, SCALE)
            prev_aff = hi
            row = moments[h]
            sites = int(row["sites"])
            assert sq == int(row["canonical_squares"])
            C = F(r*int(row["paired_collisions"]), sites**2)
            T = F(p*int(row["pair_squares"]), sites**2)
            D = F(p*int(row["sum_squares"]), r*sites)
            assert C >= 1 and T >= 1 and D > 0
            pair = 1/(C+T)
            length = 1/(C*(1+D))
            assert max(pair, length) <= overlap
            result.append([h, below, mass, int(denominator*overlap), denominator,
                           int(SCALE*overlap), lo, hi, int(SCALE*pair),
                           int(SCALE*length), -((-SCALE*D.numerator)//D.denominator)])
        assert next(reader, None) is None
    print("Last overlap and comparisons", *result[-1])
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=int, default=9)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    hdr = ("h,short_pairs,short_mass,overlap_num,overlap_den,overlap_lo_x1e12,"
           "affinity_lo_x1e12,affinity_hi_x1e12,pair_lo_x1e12,length_lo_x1e12,"
           "length_mean_hi_x1e12")
    compare(DATA/"overlap.csv", hdr, compute(DATA, options.direct), options.write)
