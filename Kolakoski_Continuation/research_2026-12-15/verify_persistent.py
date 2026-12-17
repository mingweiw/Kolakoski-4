#!/usr/bin/env python3
"""Small independent tests of the nested-tile and overlap estimates."""
import argparse
from fractions import Fraction as F
from itertools import product
from math import isqrt


def build(bits, ordinary=False):
    # Every output letter remembers its full ascent as trits. Keep the
    # partitions into all nested subtiles independently of these trits.
    letters = [(bits[0], ())]
    endpoints = [[0, 1]]
    precursors = []
    for color in bits[1:]:
        below = []
        bounds = [0]
        L = len(letters)
        precursors.append(F(2*sum(a == 2 for a, _ in letters)-L, L)**2)
        for a, ascent in letters:
            below.append((color if ordinary else 3-color, (a-1,) + ascent))
            if a == 2:
                below.append((color, (2,) + ascent))
            color = 3-color
            bounds.append(len(below))
        endpoints = [list(range(len(below)+1))] + [
            [bounds[j] for j in ends] for ends in endpoints]
        letters = below
    prefix = [0]
    for a, _ in letters:
        prefix.append(prefix[-1]+2*a-3)
    nested = [[] for _ in letters]
    for partition in endpoints:
        for i, j in zip(partition, partition[1:]):
            s = F(prefix[j]-prefix[i], j-i)**2
            for k in range(i, j):
                nested[k].append(s)
    return letters, nested, precursors


def ceil_root(x):
    # Exact upward dyadic bound on a square root.
    n = x.numerator << 112
    d = x.denominator
    a = isqrt(n//d)
    return a + (a*a*d != n)


def experiment(last, overlap, ordinary=False):
    full = {}
    mins = {}
    for N in range(last+1):
        V = {}
        kinds = set()
        bound = 0
        for bits in product((1, 2), repeat=N+1):
            letters, nested, precursors = build(bits, ordinary)
            # exp(u/72) <= 1/(1-u/72) for every squared mean u.
            value = F(len(letters)*2**N, 3**N)
            for u in precursors:
                value /= (1-u/72)**2
            bound += ceil_root(value)
            L = len(letters)
            v = sum(precursors, F())
            # A check of the stopped partition for all distinct thresholds.
            # Each surviving leaf must support all its ancestral tests.
            mean = F(sum(2*d-3 for d, _ in letters), L)
            path = [min(xs) for xs in nested]
            for p in set(path):
                persistent = sum(x > p for x in path)
                assert max(0, abs(mean)*L-persistent)**2 <= p*L*L
            for (a, ts), xs in zip(letters, nested):
                assert (a, ts) not in kinds
                kinds.add((a, ts))
                assert full.setdefault(ts, xs[-1]) == xs[-1]
                assert mins.setdefault(ts, min(xs)) == min(xs)
                assert V.setdefault(ts, v) == v
                # Verify the two projections independently on every slot.
                for h in range(N):
                    assert full[ts[:h]] == xs[h]
                    assert full[ts[N-h:]] == precursors[h]
        assert len(kinds) == 2*3**N
        assert bound <= 2**(56+N+1)
        print(N, len(kinds), "slots, directed moment bound", f"{bound/2**(56+N+1):.10f}")
        if N <= overlap:
            for ts in product(range(3), repeat=2*N):
                blocks = [ts[s:s+N] for s in range(N+1)]
                # The sum over ALL later minima cannot exceed the budget
                # of the first block. This tests every persistence cutoff.
                assert sum((mins[x] for x in blocks[1:]), F()) <= V[blocks[0]]
    print(f"All slots through {last}, all overlapping strings through {min(last,overlap)}.")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--through", type=int, default=6)
    p.add_argument("--overlap", type=int, default=4)
    p.add_argument("--ordinary", action="store_true", help="use ordinary run integration")
    a = p.parse_args()
    assert __debug__ and 0 <= a.overlap <= a.through
    experiment(a.through, a.overlap, a.ordinary)


if __name__ == "__main__":
    main()
