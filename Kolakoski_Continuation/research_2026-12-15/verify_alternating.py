#!/usr/bin/env python3
"""Check alternating-sum numerators with explicit trits and both orientations."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def expand_at_sites(word, color):
    new = []
    for a, trits in word:
        if a == 1:
            new.append((color, (0,)+trits))
        else:
            new.extend(((color, (1,)+trits), (color, (2,)+trits)))
        color = 3-color
    return new


def literal(h, ks):
    out = {k: [0]*3 for k in ks}
    mass = 0
    for phases in product((1, 2), repeat=h+1):
        x = [(phases[0], ())]
        for b in phases[1:]:
            x = expand_at_sites(x, b)
        mass += len(x)
        for k in ks:
            buckets = defaultdict(lambda: [0]*8)
            alt = 0
            for i, (a, z) in enumerate(x):
                buckets[a, z[:k], i % 2][alt % 8] += 1
                alt += (-a if i % 2 else a)
            for v in buckets.values():
                for ix, t in enumerate((2, 4, 8)):
                    w = [sum(v[i::t]) for i in range(t)]
                    out[k][ix] += sum(abs(v-w[j+t//2])
                                      for j, v in enumerate(w[:t//2]))
    assert mass == 2*3**h
    return out


def check_coordinates():
    # Recover A and B from the section parities. Test every positive
    # input up to length 7, including the empty word.
    def children(x):
        return [tuple((1+(i+b) % 2) for i, a in enumerate(x) for _ in range(a))
                for b in (0, 1)]

    def recover(x, bits):
        y, z = children(x)
        parity = len(y) % 2
        if bits == 1:
            return parity
        p = recover(children(y)[0], bits-1)
        q = recover(children(z)[0], bits-1)
        return ((2*(p+q)+3*parity)*pow(9, -1, 2**bits)) % 2**bits

    for n in range(8):
        for x in product((1, 2), repeat=n):
            y, z = children(x)
            a = recover(x, 3)
            b = 3*a-2*recover(y, 2)
            assert a == sum(x) % 8 and b % 8 == (sum(x[::2])-sum(x[1::2])) % 8
            assert b % 8 == (sum(z)-sum(y)) % 8
    for eps, threshold in ((Fraction(1, 720), Fraction(15325, 100000)),
                           (Fraction(1, 9), Fraction(1, 10))):
        d = 2/(1-eps)
        c = (1+eps)/(2*(1-eps))*(1+d+(d**2+d**3)/2)
        assert 1/(2+c) > threshold
        if eps == Fraction(1, 3*240):
            c4 = (1+eps)/(2*(1-eps))*(1+d)
            assert 1/(2+c4) > Fraction(28, 100)
            assert threshold > Fraction(3, 20)
    # Both diagonals in (7). Check all possible residues under the
    # hypothesis that all four grandchild digit sums are even.
    for a, b, c, d in product(range(0, 8, 2), repeat=4):
        if 2*(c-b) % 8 == 2*(d-a) % 8 != 0:
            assert sum(n % 4 == 2 for n in [a, b, c, d]) == 2
    print("section parities, grandchild pairs and component bounds checked")


def verify(path, direct):
    check_coordinates()
    values = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            h, k, n, *nums = map(int, row.values())
            assert (h, k) not in values and 0 <= k <= h and h >= 1
            assert len(nums) == 3 and n == 2*3**h
            assert all(0 <= r <= n and r % 2 == 0 for r in nums)
            if h == k:
                assert nums == [n]*3
            values[h, k] = nums
    for h in range(1, max(h for h, k in values)+1):
        ks = sorted(k for j, k in values if j == h)
        assert ks and ks == list(range(ks[-1]+1))
        expected = literal(h, ks) if h <= direct else {}
        for k in ks:
            t = values[h, k]
            if expected:
                assert t == expected[k], (h, k, t, expected[k])
            if k > 0:
                assert all(a <= b for a, b in zip(values[h, k-1], t))
            if h > max(1, k):
                assert all(a*3 >= b for a, b in zip(values[h-1, k], t))
    print(f"checked {len(values)} rows through h={h}, literal trits through h={min(h,direct)}")
    for (i, k), row in sorted(values.items()):
        if i == h:
            print(i, k, *(f"{t/(2*3**i):.9f}" for t in row))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, default=DATA / "alternating.csv")
    cli.add_argument("--direct", type=int, default=8)
    args = cli.parse_args()
    verify(args.input, args.direct)
