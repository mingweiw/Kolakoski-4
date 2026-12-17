#!/usr/bin/env python3
"""Rational checks for the joint and independent lists and slot comparison."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

from verify_band_counts import D, pieces, expand

ETA = F(1,4)
CAP = 3


def bits(k):
    return product((1,2),repeat=k)


@lru_cache(None)
def tile(key,ordinary):
    if len(key) == 1:
        return bytes(key)
    return expand(tile(key[:-1],ordinary),key[-1],ordinary)


def experiment(s,last,ordinary):
    # At time i a joint atom has denominator 3**(s+i).
    # In the independent law use 3**(s+2*i).
    prev = {}
    for key in bits(s):
        L = sum(tile(key,ordinary))
        prev[key,()] = (L,L)
    assert sum(a for a,b in prev.values()) == 3**s
    ratios = [{k:F(1) for k in prev}]
    steps = Counter()
    pairs = tests = empty = failures = 0
    for i in range(1,last+1):
        next_layer = {}
        joint = Counter()
        reference = Counter()
        ratios.append({})
        a,b = s+i-1,i-1
        inner = {v:tile(v,ordinary) for v in bits(i)}
        for key in bits(s+i):
            T = tile(key,ordinary)
            L = sum(T)
            assert L == len(tile(key+(1,),ordinary))
            expansion = pieces(key,s,ordinary)
            assert b"".join(w for v,w in expansion) == T
            c = Counter(v for v,w in expansion)
            assert len(expansion) == sum(tile(key[:s],ordinary))
            for v,w in inner.items():
                # Include impossible joint atoms. The reference law
                # assigns them a positive probability.
                p = c[v]*sum(w)
                q = L*sum(w)
                next_layer[key,v] = p,q
                parent = key[:-1],v[:-1]
                joint[parent] += p
                reference[parent] += q
                ratios[i][key,v] = F(3**i*p,q)
                assert ratios[i][key,v] == F(3**i*c[v],L)
                empty += p == 0
                pairs += 1

            for m in range(i):
                d = m+1
                C = D(m)
                g = F(2*L,3*len(T))
                good = Counter()
                total = Counter()
                lost = 0
                for v,n in c.items():
                    w = inner[v]
                    before = ratios[i-d][key[:-d],v[:-d]]
                    current = ratios[i][key,v]
                    assert before > 0
                    r = F(D(b)*n,len(T))/g
                    assert current == r
                    bad = current > (1+ETA)*before
                    if bad:
                        lost += n*len(w)
                        failures += 1
                    for z,block in pieces(v,b-m,ordinary):
                        assert tile(z,ordinary) == block
                        total[z] += n
                        if not bad:
                            good[z] += n
                    # A rational lower bound for minus log of the
                    # one-step ratio on each residue class modulo d.
                    x = (1+CAP/current)/(1+CAP/before)
                    inc = F(1)-x
                    low = inc + max(inc,F(0))**2/2
                    if bad and current <= CAP:
                        assert inc > 0 and inc*inc/2 >= ETA**2/18
                    steps[d,i%d] += F(n*sum(w),3**(s+i))*low
                direct = Counter(z for z,w in pieces(key,a-m,ordinary))
                assert direct == total
                # Each copy supplies precisely one site at every offset.
                assert sum(n*len(tile(z,ordinary)) for z,n in total.items()) == len(T)
                assert max(good.values(),default=0)*C <= len(T)*(1+ETA)*g
                delta = sum(len(tile(z,ordinary))*max(C*n-len(T),0)
                            for z,n in total.items())
                delta = F(delta,C*len(T))
                assert abs(g-1) <= F(2,3)*delta
                assert delta <= 6*(ETA+F(lost,len(T)))
                tests += 1

        assert len(reference) == len(prev) == len(joint)
        for atom,(p,q) in prev.items():
            assert joint[atom] == 3*p and reference[atom] == 9*q
        prev = next_layer
        # Each partial sum is at most log(4)<7/5, and nonnegative.
        assert all(0 <= x < F(7,5) for x in steps.values())
    assert failures and empty
    return pairs,empty,tests,failures


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    args = p.parse_args()
    for ordinary in (False,True):
        totals = [0]*4
        for s in range(1,6 if args.extended else 4):
            got = experiment(s,6 if args.extended else 4,ordinary)
            totals = [a+b for a,b in zip(totals,got,strict=True)]
        print("ordinary" if ordinary else "shifted",
              "pairs, zero atoms, slot checks, increases",totals,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
