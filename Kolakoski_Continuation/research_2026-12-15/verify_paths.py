#!/usr/bin/env python3
"""Literal checks of the two forward sampling laws and transfer identities."""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
import argparse

from verify_alternating import expand_at_sites
from verify_returns import expand

Q = F(3, 2)


def paths(last):
    words, sums = {}, {():1}
    names = []
    comparisons = total = 0
    for j in range(last+1):
        names.append({})
        digits = set()
        for key in product((1, 2), repeat=j+1):
            w = [(key[0], ())] if j == 0 else expand_at_sites(words[key[:-1]],key[-1])
            assert len(w) == sums[key[:-1]]
            words[key] = w
            sums[key] = sum(a for a, _ in w)
            for off, (a,z) in enumerate(w):
                assert (a,z) not in names[j]
                names[j][a,z] = key,off
                for final in ((0,) if a == 1 else (1,2)):
                    digits.add(z[::-1]+(final,))
                    total += 1
            if j:
                seed, color, *phi = key
                first = words[key[1:]]
                second = []
                if seed == 2:
                    advanced = expand((color,),tuple(phi))[1]
                    second = words[(color,)+advanced]
                assert len(first)+len(second) == len(w)
                assert [a for a,_ in first+second] == [a for a,_ in w]
                assert all(t[:-1] == z for (_,t),(_,z) in zip(w,first+second))
                # The positive loss in the one-path proof for the square.
                def loss(v):
                    d = sum(2*a-3 for a,_ in v)
                    return F(d*d,len(v)) if v else F(0)
                assert loss(first)+loss(second) >= loss(w)
        assert len(digits) == 3**(j+1) == sum(sums[k] for k in words if len(k)==j+1)
        assert len(names[j]) == 2*3**j

        for d in range(j+1):
            masses = {}
            for key,w in words.items():
                if len(key) != j+1:
                    continue
                m = Counter(names[d][a,z[:d]][0] for a,z in w)
                assert all(v%len(words[k])==0 for k,v in m.items())
                masses[key] = m
            # At lag r the tilted path law has denominator
            # 3**r * sums[prefix]. The digit sum in a_j cancels exactly.
            for r in range(1,d+2):
                part = defaultdict(Counter)
                for key,v in masses.items():
                    part[key[:-r]].update(v)
                for top,v in part.items():
                    if r <= d:
                        assert max(v.values()) <= 2**r*sums[top]
                    else:
                        assert len(v) == 2**(d+1)
                        assert all(q == len(words[k])*sums[top] for k,q in v.items())
                    comparisons += 1
    print(f"Through j={last}, {total} trit lists and {comparisons} conditional type bounds or identities passed")
    return words


def transfer(words,n):
    # The adjoint chooses exactly one of three ways to attach the
    # preceding letter. Check the corresponding change of variables.
    for h in range(1,n+1):
        masses = Counter()
        before = after = F(0)
        for edge in product((1,2),repeat=h+1):
            b = edge[1:]
            c = (b[0],)+expand((b[0],),b[1:])[1]
            k = sum((i+1)*a for i,a in enumerate(edge))**2
            for part in ([b] if edge[0]==1 else [b,c]):
                masses[part] += 1
                before += F(k*len(words[part]),2**(h+1))/Q
        assert len(masses)==2**h and set(masses.values())=={3}
        for edge in product((1,2),repeat=h+1):
            k = sum((i+1)*a for i,a in enumerate(edge))**2
            after += F(k*len(words[edge]),2**(h+1))/Q
        assert before == after
    print("Positive-operator tests passed for both seeds and every intervening phase")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--height",type=int,default=7,choices=range(1,12))
    n = p.parse_args().height
    transfer(paths(n),n)
