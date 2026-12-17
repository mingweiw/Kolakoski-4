#!/usr/bin/env python3
"""Verify the cut, conditional and counting identities for trit pressure."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import fsum, isclose, log, prod

from verify_trit_fibres import levels


def check(a,b):
    assert isclose(a,b,abs_tol=2e-10,rel_tol=2e-10), (a,b)


def forward(t):
    # Compute a full history by extending the marked seed, without any key table.
    seed = 1+int(t[0]!=0)
    bits = [seed]
    row = [seed]
    offset = 0
    for i in range(len(t)-1):
        assert row[offset] == 1+(t[i]!=0)
        mark = 1+(t[i+1]!=0)
        first = 3-mark if offset % 2 else mark
        bits.append(first)
        offset = sum(row[:offset])+(t[i]==2)
        row = [first if j%2==0 else 3-first for j,a in enumerate(row)
               for _ in range(a)]
    return tuple(bits),sum(row),sum(row[:offset])+(t[-1]==2)


def ent(m):
    total = sum(m.values())
    assert total > 0
    return fsum(-(w/total)*log(w/total) for w in m.values())


def entropy_test(h, lengths):
    check1 = check2 = 0
    sequences = list(h)
    n = len(sequences[0])
    for t in (0,.5,1,2,3):
        Z = fsum(a**t for a in lengths.values())
        p = {v:lengths[h[v]]**(t-1)/Z for v in sequences}
        check(fsum(p.values()),1)
        v = fsum(w*log(lengths[h[s]]) for s,w in p.items())
        check(ent(p),log(Z)+(1-t)*v)
        check(log(Z),ent({v:l**t for v,l in lengths.items()})+t*v)
        check1 += 1
    # Stationary Markov chain with uniform marginals and unequal transitions.
    for probabilities in ((1,1,1),(1,2,4),(7,1,1)):
        totals = Counter()
        trit = {}
        conditional = 0.
        for v,z in h.items():
            w = prod(probabilities[(a-b)%3] for a,b in zip(v,v[1:]))
            trit[v] = w
            totals[z] += w
        for i in range(n):
            joint, marginal = Counter(), Counter()
            for v,w in trit.items():
                context = v[:i],forward(v[i:])[0]
                joint[context,v[i]] += w
                marginal[context] += w
            conditional += ent(joint)-ent(marginal)
            check2 += 1
        check(conditional,ent(trit)-ent(totals))
        for t in (0,.5,1,2):
            upper = log(fsum(a**t for a in lengths.values()))
            assert ent(trit)+(t-1)*conditional <= upper+1e-10
    return check1,check2


def tables(k):
    lengths, history = {(): 1}, {(): ()}
    nconditional = gibbs = bits = 0
    for n in range(1,k+1):
        layer, full = {}, {}
        for z in product((1,2),repeat=n):
            paths = levels(z)[-1]
            layer[z] = len(paths)
            for r,t in enumerate(paths):
                assert forward(t)==(z,len(paths),r)
                assert t not in history
                full[t] = z
        assert len(full)==3**n
        history.update(full)
        lengths.update(layer)
        for i in range(n+1):
            left, right = {},{}
            for t,z in full.items():
                u = t[:i]
                a,b = (u,z), (u,history[t[i:]])
                assert left.setdefault(a,b)==b and right.setdefault(b,a)==a
                bits += 1
        g,c = entropy_test(full,layer)
        gibbs += g
        nconditional += c
    print(f"{bits} invertible history comparisons, {gibbs} Gibbs laws, "
          f"{nconditional} conditional entropy terms")
    return history,lengths


def cuts(history, lengths, last):
    cases = paths = strict = 0
    for n in range(1,last+1):
        words = [(t,z) for t,z in history.items() if len(t)==n]
        for div in product((0,1),repeat=n-1):
            points = [0]+[i+1 for i,x in enumerate(div) if x]+[n]
            groups = defaultdict(Counter)
            for t,z in words:
                b = prod(lengths[history[t[i:j]]] for i,j in zip(points,points[1:]))
                groups[z][b] += 1
            for z,counts in groups.items():
                L = lengths[z]
                assert L == sum(counts.values())
                assert sum(F(m,b) for b,m in counts.items())==1
                cases += 1
                paths += L
                strict += len(counts)>1
                # Restricted versions at a fixed ratio 4/3.
                small = [b for b in counts if 4*b < 3*L]
                large = [b for b in counts if 3*b > 4*L]
                assert sum(counts[b] for b in small)*4 <= 3*L
                assert sum(F(counts[b],b) for b in large)*4 <= 3
                for p in (.25,.5,.75):
                    def total(bs):
                        return fsum(counts[b]*b**(p-1) for b in bs)
                    assert total(counts) <= L**p+1e-12
                    assert total(small) <= L**p * .75**p+1e-12
                    assert total(large) <= L**p * .75**(1-p)+1e-12
    assert strict
    print(f"{paths} partitioned trit prefixes, {cases} exact mass identities "
          f"and restricted bounds, {strict} nonconstant products within a fiber")


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    options = parser.parse_args()
    h,l = tables(8 if options.extended else 6)
    cuts(h,l,8 if options.extended else 6)
