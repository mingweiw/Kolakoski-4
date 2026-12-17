#!/usr/bin/env python3
"""Exact small tests for the bound on bands of exceptional sizes."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product

from verify_local_likelihood import bits, tile
from verify_linear_counts import decode, parts, stats, variances


def overlap_test(n):
    iv = [((1<<b)-(1<<a)) for a in range(n) for b in range(a+1,n+1)]
    families = 0
    for subset in range(1,1<<len(iv)):
        use = [v for j,v in enumerate(iv) if (subset>>j)&1]
        # Delete any interval covered by the others.
        for v in use[:]:
            other = 0
            for w in use:
                if w != v:
                    other |= w
            if not v & ~other:
                use.remove(v)
        assert use
        assert all(sum((v>>i)&1 for v in use) <= 2 for i in range(n))
        families += 1
    return families


def witness_test(n):
    tests = 0
    for w in range(1,1<<n):
        marks = [x for x in range(n) if (w>>x)&1]
        rate = {x:F(1) for x in marks}
        # For every scope d, tabulate the best observed multiplicity divided by d.
        for d in range(1,n+1):
            for start in range(n+1-d):
                inside = [x for x in marks if start <= x < start+d]
                cost = F(len(inside),d)
                for x in inside:
                    rate[x] = min(rate[x],cost)
            for a in range(n):
                for b in range(a+1,n+1):
                    p = sorted(rate[x] for x in marks if a <= x < b)
                    limit = min(n,b+d)-max(0,a-d)
                    for r,z in enumerate(p,1):
                        assert z*2*limit >= r
                        tests += 1
    return tests


def cutoff(s,last,ordinary):
    tiny = F(1,5)
    cap = 5
    law = [{(u,()):(sum(tile(u,ordinary)),F(1),1+cap) for u in bits(s)}]
    atoms = jumps = small = conditional = 0
    for i in range(1,last+1):
        layer = {}
        for u in bits(s+i):
            word = tile(u,ordinary)
            L = sum(word)
            occ = Counter(v for v,w in parts(u,i-1,ordinary))
            lost = 0
            for v,c in occ.items():
                t = tile(v,ordinary)
                p = c*sum(t)
                r = F(c*3**i,L)
                if r < 2*tiny:
                    lost += c*len(t)
                    small += 1
                layer[u,v] = p,r,1+cap*min(1/r,1/tiny)
                atoms += 1
            assert F(lost,len(word)) <= F(8,3)*tiny
        assert sum(p for p,r,h in layer.values()) == 3**(s+i)
        for d in range(1,i+1):
            prior = law[i-d]
            masses = Counter()
            for (u,v),(p,r,h) in layer.items():
                key = u[:-d],v[:-d]
                masses[key] += p*h
                _,r0,h0 = prior[key]
                if 2*tiny <= r <= cap and r > F(5,4)*r0:
                    assert 9*h <= 8*h0
                    jumps += 1
            for key,(p,r,h) in prior.items():
                assert masses[key] <= p*(3**d)*h
                conditional += 1
        law.append(layer)
    return atoms,jumps,small,conditional


def differences(n,ordinary):
    # All suffix lengths of the same trit path. Include the marked digit tilt.
    v = variances(n,ordinary)
    sq = Counter()
    labels = {}
    for h in range(n):
        for t in product(range(3),repeat=h+1):
            key,_,_ = decode(t,ordinary)
            labels[t] = stats(key,0,ordinary)[0]
    paths = 0
    for t in product(range(3),repeat=n):
        g = [labels[t[-1-a:]] for a in range(n)]
        for l in (1,2):
            for height in range(l,n):
                total = F()
                a = l
                while a < height:
                    d = min(2*a,height)
                    inc = (g[d]-g[l])**2-(g[a]-g[l])**2
                    sq[l,height,a,d] += inc**2
                    total += inc
                    a *= 2
                assert total == (g[height]-g[l])**2
                paths += 1
    for (l,height,a,d),x in sq.items():
        assert x/(3**n) <= F(16,3)*(v[0,a][0]-v[0,d][0])
    return paths


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    ext = p.parse_args().extended
    print("interval families",overlap_test(5 if ext else 4),
          "interval thresholds",witness_test(10 if ext else 7),flush=True)
    for ordinary in (False,True):
        counts = [0]*4
        for s in range(1,7 if ext else 4):
            # At s=6 small positive ratios first pass the lower threshold.
            row = cutoff(s,6 if ext and s <= 5 else 4,ordinary)
            counts = [v+w for v,w in zip(counts,row,strict=True)]
        assert counts[1] and (not ext or counts[2])
        print("ordinary" if ordinary else "shifted",
              "atoms, jumps, small, conditional", counts,
              "telescoping tests", differences(7 if ext else 5,ordinary),
              flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
