#!/usr/bin/env python3
"""Check the sibling ledger. Rebuild small trees with literal concatenated words."""
import argparse
import csv
from fractions import Fraction
from itertools import groupby
from pathlib import Path

FILE = Path(__file__).resolve().parent/"data/sibling_signs.csv"
HEAD = "start,sign,height,tried,ties,opposite,both,peak,length,key".split(",")
FLIP = bytes.maketrans(b"\1\2", b"\2\1")


def lift(pair, bit):
    # Use a single alternating list through the join. Split at the new cut.
    word, cut = pair
    out = bytearray()
    for i, n in enumerate(word):
        out.extend(bytes((1+(bit ^ (i & 1)),))*n)
    return bytes(out), sum(word[:cut])


def literal(t, side, cap):
    branches = [(1, (b"\2\2", 1))]
    for h in range(1, t):
        branches = [(k+(bit << h), lift(pair, bit))
                    for k, pair in branches for bit in (0, 1)]
    for h in range(t, cap+1):
        tied = opp = 0
        new = []
        peak, length, key = 0, 1, 0
        for k, pair in branches:
            w, split = lift(pair, 0)
            l, r = w[:split], w[split:]
            a = l.count(2)-l.count(1)
            b = r.count(2)-r.count(1)
            if a*b == 0:
                tied += 1
                continue
            if a*b < 0:
                opp += 1
                continue
            if a*side < 0:
                w = w.translate(FLIP)
                k += 1 << h
            new.append((k, (w, split)))
            n, d = min(((abs(a), len(l)), (abs(b), len(r))),
                       key=lambda u: Fraction(*u))
            if n*length > peak*d or (n*length == peak*d and k < key):
                peak, length, key = n, d, k
        yield t, side, h, len(branches), tied, opp, len(new), peak, length, key
        if not new:
            return
        branches = new


def check(path, depth):
    # Numerical steps in sibling_laws.md. No floating point is used.
    assert Fraction(1200, 1199*52) < Fraction(1, 51)
    assert 1199**(64*51)*50**(50*31) > 800**(64*51)*2**(33*51)*51**(51*31)
    assert Fraction(1, 16) <= Fraction(2, 31)
    with path.open(newline="") as f:
        it = csv.reader(f)
        assert next(it) == HEAD
        rows = [tuple(map(int, row)) for row in it]
    assert rows
    top = rows[-1][0]
    groups = [(key, list(g)) for key, g in groupby(rows, lambda v: v[:2])]
    assert [k for k, _ in groups] == [(t, s) for t in range(1, top+1) for s in (-1, 1)]
    checks = 0
    for (t, sign), g in groups:
        left = 1 << (t-1)
        for i, v in enumerate(g):
            _, _, h, tried, ties, opp, both, peak, den, k = v
            assert h == t+i and tried == left > 0
            assert min(ties, opp, both) >= 0 and tried == ties+opp+both
            # Reversing both words in opposite order has no fixed point for t>1.
            if t > 1:
                assert not (ties | opp | both) & 1
            if both:
                assert 1 <= peak <= den <= 2**h and (peak-den) % 2 == 0
                assert k & 1 and 1 <= k < 2 << h
            else:
                assert (peak, den, k) == (0, 1, 0)
            left = both
        assert left == 0, ("cutoff did not reach extinction", t, sign)
        if sign == -1:
            first = g[0]
        else:
            assert g[0][2:7] == first[2:7]
            assert Fraction(*g[0][7:9]) == Fraction(*first[7:9])
        if t <= depth:
            assert g == list(literal(t, sign, g[-1][2])), (t, sign)
            checks += sum(v[3] for v in g)
    print(f"Both signs eliminated for every start 1 to {top}. "
          f"{len(rows):,} layers checked, {checks:,} literal trials through start {min(top,depth)}.")


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--extended", action="store_true")
    arg.add_argument("--source", type=Path, default=FILE)
    opt = arg.parse_args()
    check(opt.source, 12 if opt.extended else 9)
