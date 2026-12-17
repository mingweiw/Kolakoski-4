#!/usr/bin/env python3
"""Finite tests of variable-height multiplicities and reversed prefix covers."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as F
from argparse import ArgumentParser
from itertools import product

from verify_observations import word_and_integral
from verify_levels import realize
from verify_raw import height


@lru_cache(maxsize=30000)
def depth(w):
    return max(0, height(w)-3)


def tree(k, end):
    w, s = word_and_integral(500000)
    keys = [set() for _ in range(k+1)]
    for i in range(end):
        label = (w[i],)
        keys[0].add(label)
        for h in range(1, k+1):
            label += (2-i%2,)
            i = s[i]
            keys[h].add(label)
    return keys


def positions(k, end, sizes, full=False):
    keys = tree(k, end)
    seen = defaultdict(set)
    counts = Counter()
    trits = [set() for _ in range(k+1)]
    trits[0].add(())
    addr = windows = 0
    for h in range(1, k+1):
        for path in product(range(3), repeat=h):
            for last in (1, 2):
                key, v, r = realize(path, last)
                if not full and key+(v[0],) not in keys[h]:
                    continue
                addr += 1
                trits[h].add(path)
                for n in sizes:
                    if r+n > len(v):
                        break
                    raw = v[r:r+n]
                    j = depth(raw)
                    assert j <= h
                    seen[raw].add(path[h-j:])
                    if j:
                        assert path[:h-j] in trits[h-j]
                    counts[raw, h] += 1
                    windows += 1
    mx = max(map(len, seen.values()))
    assert mx <= 15
    if full:
        assert all(len(ts) == 3**i for i, ts in enumerate(trits))
    weight = F(2, 7)
    series = sum(len(ts)*weight**i for i, ts in enumerate(trits))
    costs = Counter()
    for (raw, h), amount in counts.items():
        j = depth(raw)
        assert amount <= len(seen[raw])*len(trits[h-j])
        costs[raw] += amount*weight**(h-j)
    assert max(costs.values()) <= mx*series
    return addr, windows, mx


def reverse_cuts(k):
    # Compute the least cost of any prefix cut to a given finite depth.
    # Use the full ternary tree and the two-symbol golden mean shift. The
    # latter has rate log(phi), so a rational 8/5 is a valid smaller rate base.
    cuts = 0
    for alph, base in [(3, F(3)), (2, F(8, 5))]:
        def cap(v, n):
            nonlocal cuts
            this = base**(-len(v))
            if n == 0:
                return this
            outgoing = sum(cap(v+(i,), n-1) for i in range(alph)
                           if alph == 3 or i == 0 or v[-1:] != (1,))
            cuts += 1
            return min(this, outgoing)
        assert cap((), k) == 1
    return cuts


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--extended", action="store_true")
    ext = p.parse_args().extended
    sizes = (2, 4, 8, 10, 15, 21, 32, 45, 66)
    for mode in (True, False):
        values = positions(9 if ext else 7, 139 if ext else 30, sizes, mode)
        print("All keys" if mode else "Finite W keys",
              "gave %d addresses, %d windows and up to %d short trit lists per word." % values)
    print("Verified prefix capacities at", reverse_cuts(9 if ext else 6), "vertices.")
