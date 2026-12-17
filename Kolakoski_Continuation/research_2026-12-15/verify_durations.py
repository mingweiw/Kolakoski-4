#!/usr/bin/env python3
"""Exact comparisons for adaptive durations in the raw dimension proof."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod

from verify_returns import expand
from verify_trit_pressure import forward


@lru_cache(maxsize=100000)
def size(path):
    return forward(path)[1]


def layers(colors):
    row = (2,)
    paths = [()]
    out = [(row, paths)]
    for c in colors:
        paths = [p+(t,) for p,a in zip(paths,row,strict=True)
                 for t in ((0,) if a == 1 else (1,2))]
        row = expand(row, (c,))[0]
        assert len(paths) == len(row)
        out.append((row,paths))
    return out


def sampled(rows, k, M, a, b):
    """Sample all possible outcomes by propagating exact integer denominators."""
    n = len(rows)-1
    assert M > k >= 3 and b**M >= a**(M+k-1)
    high = [a**j for j in range(n+1)]
    forbidden = [b**j for j in range(n+1)]

    def visit(i, p, partition, B, denom, covered):
        word, paths = rows[i]
        if i == n:
            t = paths[p]
            assert 1 <= B <= 5**len(partition)*denom
            pos = 0
            lengths = []
            for m in partition:
                assert t[pos] in (1,2)
                lengths.append(size(t[pos:pos+m]))
                pos += m
            assert prod(lengths) == B and pos == n
            assert forward(t)[1:] == (len(word),p)
            for u in range(n-M+1):
                hit = any(size(t[u:u+j]) > forbidden[j] for j in range(M,n-u+1))
                assert not hit or u in covered
            yield t, partition, B, denom, len(covered)
            return
        assert word[p] == 2
        # Start at the actual position. Compute the intervals in descendant
        # rows by literal partial sums independently of the trit decoder.
        left, right = p,p+1
        bounds = []
        for j in range(i,n):
            w = rows[j][0]
            left, right = sum(w[:left]),sum(w[:right])
            bounds.append((left,right))
        m = next((j for j in range(M,n-i+1)
                  if bounds[j-1][1]-bounds[j-1][0] >= high[j]),min(k,n-i))
        if m >= M:
            covered = covered | set(range(i,i+m))
        l,r = bounds[m-1]
        w = rows[i+m][0]
        options = [j for j in range(l,r) if i+m == n or w[j] == 2]
        assert len(options)*5 >= r-l > 0
        for q in options:
            yield from visit(i+m,q,partition+(m,),B*(r-l),denom*len(options),covered)
    return visit(0,0,(),1,1,set())


def checks(n):
    k, M = 3, 6
    a, b = F(29,20),F(5,3)
    scale = F(3,2)
    data = defaultdict(Counter)
    exact = defaultdict(Counter)
    totals = {j:Counter() for j in range(1,n+1)}
    words = counts = mixed = checks = 0
    for j in range(1,n+1):
        for z in product((1,2),repeat=j):
            if j < n:
                L = len(expand((2,),z)[0])
            else:
                rows = layers(z)
                L = len(rows[-1][0])
                leaves = list(sampled(rows,k,M,a,b))
                assert sum(F(1,d) for _,_,_,d,_ in leaves) == 1
                assert len(set(t for t,*_ in leaves)) == len(leaves)
                assert sum(F(1,B) for _,_,B,_,_ in leaves if B > scale*L) <= 1/scale
                for t, partition, B, d, long_length in leaves:
                    assert len(partition) <= n//k+1
                    assert long_length == sum(m for m in partition if m >= M)
                    assert all(r >= k for r in partition[:-1])
                    data[partition][L,B,d] += 1
                    exact[partition,t][L,B,d] += 1
                    mixed += 0 < long_length < n
                words += len(leaves)
                counts += 1
            totals[j][L] += 1
    assert len(data) <= sum(comb(n-1,i) for i in range(n//k+1))
    assert max(sum(c.values()) for c in exact.values()) <= 2
    for t in (-1,-2,-4):
        Z = {j:sum(w*F(L)**t for L,w in layer.items())
             for j,layer in totals.items()}
        for partition,observed in data.items():
            # Joint law summed over the last orientations, restricted to
            # L/B > 3/2. Also check the sharper version divided by the
            # actual cost B/d before replacing it by 5^r.
            raw = sum(w*F(L)**t/d for (L,B,d),w in observed.items() if L > scale*B)
            corrected = sum(w*F(L)**t/B for (L,B,d),w in observed.items() if L > scale*B)
            product_bound = 2*scale**t*prod(Z[j] for j in partition)
            assert raw <= 5**len(partition)*corrected
            assert corrected <= product_bound
            checks += 1
        assert sum(w*F(L)**t/d for p in data.values() for (L,B,d),w in p.items()) == Z[n]
    assert len(data) > 1 and mixed
    print(f"{counts} oriented trees, {words} admissible outcomes, "
          f"{len(data)} different partitions, {mixed} mixed outcomes, "
          f"{checks} exact partition comparisons")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extended',action='store_true')
    args = parser.parse_args()
    checks(11 if args.extended else 8)
