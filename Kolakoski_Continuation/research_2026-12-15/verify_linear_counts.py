#!/usr/bin/env python3
"""Rational finite tests for the linear global count criterion."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from verify_band_counts import D, pieces
from verify_local_likelihood import bits, tile


def decode(trits, ordinary):
    """Return the list, the final position, and the penultimate position."""
    letters = [1 if t == 0 else 2 for t in trits]
    key, pos = (letters[0],), 0
    for j,t in enumerate(trits):
        word = tile(key,ordinary)
        assert word[pos] == letters[j]
        child = int(t == 2)
        prev, pos = pos, sum(word[:pos])+child
        if j+1 < len(letters):
            color = letters[j+1]
            if (prev % 2) ^ (not ordinary and child == 0):
                color = 3-color
            key += (color,)
    return key,pos,prev


@lru_cache(None)
def parts(key, depth, ordinary):
    return pieces(key,len(key)-1-depth,ordinary)


@lru_cache(None)
def stats(key,m,ordinary):
    """Three slot events, one of them dependent on the offset."""
    t = tile(key,ordinary)
    row = parts(key,m,ordinary)
    return (F(t.count(2),len(t)),
            F(sum(len(v) for k,v in row if k[0] == 2),len(t)),
            F(sum(k[0] == 2 for k,v in row),len(t)))


def variances(n, ordinary):
    v = {}
    for m in range(min(n,3)):
        p = (F(1,2),F(sum(len(tile(u,ordinary)) for u in bits(m+1)
                          if u[0] == 2),D(m)),F(2**m,D(m)))
        for j in range(m,n):
            mean = [F(0)]*3
            square = [F(0)]*3
            for key in bits(j+1):
                w = F(len(tile(key,ordinary)),D(j))
                for a,x in enumerate(stats(key,m,ordinary)):
                    mean[a] += w*x
                    square[a] += w*(x-p[a])**2
            assert tuple(mean) == p
            v[m,j] = square
    return v


def run(limit,ordinary):
    variance = variances(limit,ordinary)
    decoded = {}
    suffix = {}
    paths = atoms = nests = refreshed = changed = 0
    for n in range(1,limit+1):
        seen = Counter()
        for t in product(range(3),repeat=n):
            u,o,x = decode(t,ordinary)
            assert 0 <= o < sum(tile(u,ordinary))
            assert (u,o) not in suffix
            suffix[u,o] = t
            decoded[t] = u,o,x
            seen[u,x] += 1
            paths += 1
        assert sum(sum(tile(u,ordinary)) for u in bits(n)) == 3**n
        for key in bits(n):
            # A mark with digit d has exactly d lifts at this last step.
            assert all(seen[key,x] == d for x,d in enumerate(tile(key,ordinary)))

        for s in range(1,n):
            i = n-s
            pairs = Counter()
            locations = {}
            for t in product(range(3),repeat=n):
                u,o,_ = decoded[t]
                v,z,_ = decoded[t[s:]]
                pairs[u,v] += 1
                if (u,v) not in locations:
                    locations[u,v] = Counter()
                locations[u,v][z] += 1

            joint_mass = Counter()
            ref_mass = Counter()
            projections = Counter()
            joint_error = Counter()
            for u in bits(n):
                L = sum(tile(u,ordinary))
                counts = Counter(v for v,w in parts(u,i-1,ordinary))
                for v in bits(i):
                    l = sum(tile(v,ordinary))
                    c = counts[v]
                    p = pairs[u,v]
                    q = L*l
                    assert p == c*l
                    assert F(3**i*p,q) == F(3**i*c,L)
                    atoms += 1
                    # Common kernel. For each possible fresh inner position
                    # the joint numerator is c and the reference one is L.
                    if c:
                        assert len(locations[u,v]) == l
                        assert set(locations[u,v].values()) == {c}
                    for z in range(l):
                        assert F(3**i*c,L) == F(3**i*p,q)
                        t = suffix[v,z]
                        joint_mass[t] += c
                        ref_mass[t] += L
                        refreshed += 1
                        if c and l > 1:
                            changed += 1
                    if not c:
                        continue
                    for m in range(min(i,3)):
                        vals = zip(stats(u,m,ordinary),stats(v,m,ordinary),strict=True)
                        for a,(x,y) in enumerate(vals):
                            diff = (x-y)**2
                            projections[m,a] += F(c*len(tile(v,ordinary)),D(n-1))*diff
                            joint_error[m,a] += F(p,3**n)*diff
            assert len(joint_mass) == len(ref_mass) == 3**i
            assert set(joint_mass.values()) == {3**s}
            assert set(ref_mass.values()) == {3**n}
            for (m,a),v in projections.items():
                assert v == variance[m,i-1][a]-variance[m,n-1][a]
                assert F(2,3)*v <= joint_error[m,a] <= F(4,3)*v
                nests += 1
    assert changed and nests
    return paths,atoms,nests,refreshed


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    args = parser.parse_args()
    for ordinary in (False,True):
        print("ordinary" if ordinary else "shifted",
              "trit words, list pairs, variance tests, fresh atoms",
              run(9 if args.extended else 6,ordinary),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
