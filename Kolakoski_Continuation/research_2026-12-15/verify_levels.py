#!/usr/bin/env python3
"""Exact short-block checks for the raw level-set construction."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm

from verify_complexity import extend
from verify_raw import height
from verify_thresholds import reciprocal

A, B = (1, 2, 2), (0, 0, 1)


def realize(ts, last=1):
    # Descend literally from these trits, ending with marked digit 'last'.
    w = bytes([A[ts[0]]])
    pos, history = 0, [w[0]]
    for i, t in enumerate(ts):
        assert w[pos] == A[t]
        marked = A[ts[i+1]] if i+1 < len(ts) else last
        color = 3-marked if pos % 2 else marked
        history.append(color)
        pos = sum(w[:pos]) + B[t]
        w = extend(w, color)
        assert w[pos] == marked
    return tuple(history[:-1]), w, pos


def table(k):
    counts = Counter()
    loc = {}
    for ts in product(range(3), repeat=k):
        recipe, w, p = realize(ts)
        counts[recipe] += 1
        loc[ts] = (recipe, len(w), p)
    assert len(counts) == 2**k
    assert len({(r, p) for r, _, p in loc.values()}) == 3**k
    assert all(counts[r] == d for r, d, _ in loc.values())
    den = lcm(*counts.values()) * 2**k
    mass = {ts: den//(d*2**k) for ts, (_, d, _) in loc.items()}
    assert sum(mass.values()) == den
    return mass, den


def check(k, copies):
    mass, den = table(k)
    h = k*copies
    total = Counter()
    prefix = Counter()
    successes = 0
    for lists in product(mass, repeat=copies):
        ts = sum(lists, ())
        score = 1
        for block in lists:
            score *= mass[block]
        history, w, p = realize(ts)
        total[history] += score
        if k < h:
            _, nested, offset = realize(ts[k:])
            assert w[p-offset:p-offset+len(nested)] == nested
        # The other terminal orientation just complements the whole word.
        arm = w[p:]
        H = height(arm)
        assert H <= h
        if ts.count(1) >= 7:
            gap = [i for i, t in enumerate(ts) if t == 1][6]
            assert H > h-gap-1
            successes += 1
        target = max(1, h//2)
        if H >= target:
            lo, hi = 1, len(arm)
            while hi > lo+1:
                m = (lo+hi)//2
                if height(arm[:m]) >= target:
                    hi = m
                else:
                    lo = m
            z = arm[:hi]
            assert height(z) >= target > height(z[:-1])
            prefix[z] += 1
    assert len(total) == 2**h and sum(total.values()) == den**copies
    assert set(total.values()) == {F(den**copies, 2**h)}
    for z, count in prefix.items():
        assert count * reciprocal(z) <= 2*3**h
        assert count <= 2*3**(h-target)
    print(f"{copies} blocks of {k}, {3**h} addresses per digit, "
          f"{len(prefix)} first-passage prefixes, {successes} seven-sibling tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    for k, copies in [(1, 7), (2, 4), (3, 3), (4, 2)]:
        check(k, copies)
    if args.extended:
        for k, copies in [(5, 2), (2, 5)]:
            check(k, copies)
