#!/usr/bin/env python3
"""Check opposite-parity pair counts by literal addresses of marked offsets."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from verify_alternating import expand_at_sites

DATA = Path(__file__).resolve().parent / "data"


def expand(h, key):
    assert key % 2 and 0 <= key < 2**h
    w = [(2, ())]
    for i in range(1, h+1):
        w = expand_at_sites(w, 1+((key >> i) & 1))
    return w


def pairs(w, k):
    n = Counter((a, z[:k], i % 2) for i, (a, z) in enumerate(w))
    return sum(min(m, n[a, z, 1-p]) for (a, z, p), m in n.items())


def check(path, direct, out, write):
    records = {}
    with path.open() as f:
        for raw in csv.DictReader(f):
            h, k, mass, paired, zero, small, size, key = map(int, raw.values())
            assert (h, k) not in records and 0 <= k <= h
            assert mass == 2*3**(h-1) and 0 <= paired <= mass and paired % 2 == 0
            assert 0 <= zero <= 2**(h-1) and bool(zero) == (small == 0)
            assert small*mass <= size*paired
            assert 0 <= small <= size <= 2**h and small % 2 == 0
            if k:
                prev = records[h, k-1]
                assert prev[1] >= paired and prev[2] <= zero and F(prev[3], prev[4]) >= F(small, size)
            records[h, k] = (mass, paired, zero, small, size, key)
    last = max(h for h, k in records)
    maximum = {int(row["h"]): int(row["max_length"])
               for row in read(DATA / "tile_bounds.csv")}
    assert all((h, 0) in records for h in range(1, last+1))
    lines = ["h,k,first_possible_seed2_height,lower_numerator,lower_denominator"]
    for h in range(1, last+1):
        ks = sorted(k for j, k in records if j == h)
        assert ks == list(range(ks[-1]+1))
        # The Q=240 bound alone suffices for this cutoff.
        cutoff = (F(3, 2)-F(1, 480))**h/2
        first = next((i for i in range(1, h+1) if maximum[i] >= cutoff), None)
        if cutoff <= 1:
            first = 0
        assert first is not None
        for k in ks:
            mass, paired, zero, small, size, key = records[h, k]
            w = expand(h, key)
            assert size == len(w) and pairs(w, k) == small
            if h <= direct:
                values = []
                for i in range(1, 2**h, 2):
                    v = expand(h, i)
                    m = pairs(v, k)
                    values.append((F(m, len(v)), i, m, len(v)))
                assert min(values) == (F(small, size), key, small, size)
                assert sum(row[2] == 0 for row in values) == zero
                assert sum(row[2] for row in values) == paired
                assert sum(row[3] for row in values) == mass
            if k >= first or not all((j, k) in records for j in range(first, h+1)):
                lower = F(0)
            else:
                lower = min(F(*records[j, k][3:5]) for j in range(first, h+1))
            lines.append(f"{h},{k},{first},{lower.numerator},{lower.denominator}")
            if h == last:
                print(f"h={h} k={k} seed-2 minimum {small}/{size}, "
                      f"all long tiles >= {lower}, short cutoff from height {first}")
    if (26, 9) in records:
        cutoff = F(19, 20)*(F(3, 2)-F(1, 480))**26
        assert max(maximum[i] for i in range(1, 25)) == 34485 < cutoff < 34706
        assert min(F(*records[i, 9][3:5]) for i in (25, 26)) == F(46, 13679)
        assert [records[i, 9][2] for i in range(23, 27)] == [16060, 584, 0, 0]
    result = "\n".join(lines)+"\n"
    if write:
        out.write_text(result)
    else:
        assert out.read_text() == result
    print(f"all {len(records)} witnesses and all seed-2 types through h={min(last,direct)} checked")


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, default=DATA / "odd_pairs.csv")
    cli.add_argument("--out", type=Path, default=DATA / "odd_bounds.csv")
    cli.add_argument("--direct", type=int, default=8)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    check(args.input, args.direct, args.out, args.write)
