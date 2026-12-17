#!/usr/bin/env python3
"""Exact finite examples for the weighted bound using literal tile lengths."""
import argparse
from fractions import Fraction as Q
from random import Random

from phase_coverage import generators
from verify_coverage import tile


def graph(h):
    n = 1 << h
    a, b = generators(h)
    i, j = (sorted(range(n), key=p.__getitem__) for p in (a,b))
    assert all(i[a[k]] == j[b[k]] == k for k in range(n))
    return a, b, i, j


def energy(w, g):
    return sum((w[i]-w[x])**2 for p in g[:2] for i,x in enumerate(p))


def step(w, g):
    """First color is the low bit. Return 12*T*w on the suffix."""
    s = [x+y for x,y in zip(w[::2], w[1::2])]
    return [2*x+sum(s[p[i]] for p in g) for i,x in enumerate(s)]


def check_vector(w, graphs, weights):
    n = len(w)
    h = n.bit_length()-1
    s, total = sum(w), energy(w, graphs[h])
    e = Q(total,4*n)
    # W=L/q^h with q^h=3^h/n.
    for L in weights:
        lhs = sum(t*(n*x-s)**2 for x,t in zip(w,L))
        assert Q(lhs,3**h*n*n) <= 240000*Q(7,5)**h*e
    top = list(w)
    reconstructed = [0]*n
    factor = 1
    for j in range(h,0,-1):
        m = 1 << j
        lower = step(top, graphs[j-1])
        assert sum(lower) == 6*sum(top)
        delta = [12*x-lower[i//2] for i,x in enumerate(top)]
        ss = sum(x*x for x in delta)
        loss = 144*sum(x*x for x in top)-2*sum(x*x for x in lower)
        current = energy(top, graphs[j])
        assert 0 <= ss <= 2*loss
        assert 12*loss <= 31*144*current
        assert Q(current,4*m*factor**2) <= Q(5006,1000)*Q(7,5)**(h-j)*e
        for i in range(n):
            reconstructed[i] = 12*reconstructed[i]+delta[i >> (h-j)]
        # Direct sums against each weight on the full list.
        for L in weights:
            lhs = sum(t*delta[i >> (h-j)]**2 for i,t in enumerate(L))
            assert Q(lhs,3**h) <= Q(4,3)**(j+1)*Q(ss,m)
        top = lower
        factor *= 12
    assert n*top[0] == factor*s
    assert all(a+top[0] == factor*x for a,x in zip(reconstructed,w))


def verify(h, graphs, rng):
    n = 1 << h
    g = graphs[h]
    a,b,i,j = g
    permutations = (list(range(n)),i,j,[a[j[b[k]]] for k in range(n)])
    weights = []
    checks = 0
    for digit in (0,1):
        lengths = []
        for v in range(n):
            length, output = tile(h,2*v+digit)
            assert (output >> 1) == g[digit][v]
            lengths.append(length)
        assert sum(lengths) == 2*(1+digit)*3**(h-1)
        for p in permutations:
            w = [lengths[x] for x in p]
            weights.append(w)
            for r in range(h+1):
                m = 1 << r
                d = n//m
                for start in range(0,n,d):
                    # Mean of W over an actual fixed suffix.
                    assert sum(w[start:start+d])*m*3**(r+1) <= 3**h*4**(r+1)
                    checks += 1
    tests = [[1]*n,[1]+[0]*(n-1),[rng.randrange(-200,201) for _ in range(n)],
             weights[0],weights[4], [x-y for x,y in zip(weights[4],weights[5])],
             [1 if v >= n//2 else -1 for v in range(n)]]
    for v in tests:
        check_vector(v,graphs,weights)
    return checks,len(tests)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    args = parser.parse_args()
    top = 12 if args.extended else 7
    graphs = [graph(i) for i in range(top+1)]
    rng = Random(41761)
    sums = [verify(i,graphs,rng) for i in range(1,top+1)]
    assert Q(62,3)*Q(5006,1000) < 104
    assert Q(20,21) < Q(41,42)**2
    assert 104*Q(4,3)*41**2 < 240000
    assert 108+Q(3,2)*240000*81 < 30000000
    assert Q(5,7)*Q(1499984389662743,1500000000000000) > Q(71427828,10**8)
    print("Verified",sum(x for x,y in sums),"suffix bounds,",
          sum(y for x,y in sums),"telescoping decompositions through height",top)
    print("These examples supplement the matrix verification in verify_transfer.py.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
