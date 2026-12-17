#!/usr/bin/env python3
"""Finite tests of the saturated position language and fixed-end projections."""
import argparse
from collections import Counter
from functools import lru_cache

from verify_observations import word_and_integral
from verify_levels import realize
from verify_raw import height


@lru_cache(maxsize=16384)
def tile(t, digit):
    z, w, r = realize(t, digit)
    return z, w, r


def verify(depth, k):
    # Expanding the single history 2^infty. Increase the available word once
    # per generation, never relying on an estimate of its asymptotic growth.
    w, cuts = word_and_integral(2**(depth*3//4+2))
    trits = [()]
    total = checks = both = tiny = heights = 0
    for gen in range(1, depth+1):
        after = []
        for j, t in enumerate(trits):
            assert len(after) == cuts[j]
            if w[j] == 1:
                after.append((t+(0,))[-k:])
            else:
                after.extend(((t+(1,))[-k:], (t+(2,))[-k:]))
        trits = after
        if gen < k:
            continue
        # Calculate which finite histories occur by summing actual W digits
        # at every intermediate index in this one prefix.
        number = len(trits)
        for _ in range(k):
            lo, hi = 0, number
            while lo < hi:
                mid = (lo+hi)//2
                if cuts[mid] < number:
                    lo = mid+1
                else:
                    hi = mid
            assert cuts[lo] == number
            number = lo
        expected = Counter()
        for p in range(number):
            a, b = p, p+1
            y = [w[a]]
            for _ in range(k):
                y.append(2-a%2)
                a, b = cuts[a], cuts[b]
            expected[tuple(y[:-1]), b-a] += 1
            assert b <= len(trits)
            for j in range(a,b):
                t = trits[j]
                z, word, r = tile(t, w[j])
                assert z == tuple(y[:-1]) and r == j-a and word == w[a:b]
                total += 1
        frequencies = Counter(trits)
        assert sum(length for z,length in expected) == len(frequencies)
        for t,f in frequencies.items():
            z, word, r = tile(t, 1)
            assert f == expected[z, len(word)]
        # Check full and restricted lengths within each observed fiber.
        if gen == depth:
            counts = Counter()
            for t in frequencies:
                z, word, r = tile(t, 1)
                for m in range(1,k):
                    _, inside, offset = tile(t[-m:], 1)
                    assert word[r-offset:r-offset+len(inside)] == inside
                    checks += 1
                d = min(r+1,len(word)-r)
                for a in (1,2,4,8,16):
                    if d <= a:
                        counts[z,a] += 1
                if t.count(1) >= 7:
                    pos = [i for i,u in enumerate(t) if u == 1][6]
                    assert k-pos-1 < height(word[r:]) <= k
                    heights += 1
                if t.count(2) >= 7:
                    pos = [i for i,u in enumerate(t) if u == 2][6]
                    assert k-pos-1 < height(word[:r+1]) <= k
                    heights += 1
            for z,L in expected:
                for a in (1,2,4,8,16):
                    assert counts[z,a] == min(2*a,L)
                    both += 1
                    tiny += 2*a < L
            assert tiny and heights
            for p in (1,2,3,5):
                # Integer version of the upper bound for fast trit prefixes.
                mass = sum(L**p for z,L in expected)
                lengths = Counter(len(tile(t,1)[1]) for t in frequencies)
                tail = 0
                for L in sorted(lengths,reverse=True):
                    tail += lengths[L]
                    assert tail*L**(p-1) <= mass
    print(f"Literal W through {len(trits)} sites, {total} marks at depth {k}, "
          f"{checks} suffix embeddings, {both} two-end counts, "
          f"{heights} arm-height checks")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extended', action='store_true')
    args = parser.parse_args()
    verify(*( (26,11) if args.extended else (20,8) ))
