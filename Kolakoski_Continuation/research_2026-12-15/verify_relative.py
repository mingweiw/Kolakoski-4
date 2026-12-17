#!/usr/bin/env python3
"""Illustrate the Jensen gap estimates using literal positions and exact scans."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from math import isclose, log, sqrt, fsum

from phase_coverage import generators
from verify_clocks import labels, literal

POWERS = (1,1.25,1.5,1.75,2)


@lru_cache(maxsize=131072)
def phi(p,x):
    if not x:
        return 0.
    return x*log(x) if p == 1 else (x**p-x)/(p-1)


@lru_cache(maxsize=131072)
def gap(p,a,b):
    y = phi(p,a)+phi(p,b)-2*phi(p,(a+b)/2)
    assert y > 0 if a != b else y == 0
    if a+b:
        scale = (a-b)**2/(a+b)**(2-p)
        assert (.1*scale <= y <= 2*scale)
    return y


def metric(limit):
    n = 0
    for p in POWERS:
        for a,b,c in product(range(limit+1),repeat=3):
            assert sqrt(gap(p,a,c)) <= sqrt(gap(p,a,b))+sqrt(gap(p,b,c))+1e-10
            assert gap(p,a,(a+b)/2) <= gap(p,a,b)/2+1e-10
            n += 1
    return n


def compare(p,x,y,u,c,t,T):
    m = len(x)
    r = fsum(gap(p,i,j) for i,j in zip(x,y))
    rp = fsum(gap(p,i,j) for i,j in zip(u,y))
    b = fsum(gap(p,i,(j+k)/2) for i,j,k in zip(x,u,y))
    first = fsum(phi(p,(i+j)/2) for i,j in zip(x,y))
    second = fsum(phi(p,(i+j)/2) for i,j in zip(u,y))
    error = abs(rp-r)
    assert isclose(rp-r,2*(first-second),rel_tol=1e-8,abs_tol=1e-8)
    assert abs(sqrt(r)-sqrt(b)) <= sqrt(rp/2)+1e-8
    assert all(i+j+k == z for i,j,k,z in zip(x,y,u,c))
    power = p/2
    F = fsum((i**power-(t/(2*m))**power)**2 for i in x+y)
    Q = fsum((i**power-(T/m)**power)**2 for i in c)
    changes = sqrt(fsum((i**power-(z/3)**power)**2 for i,z in zip(x+y,c+c)))
    result = sqrt(2)*3**(-power)*sqrt(Q)+changes+sqrt(2*m)*abs(
              (t/(2*m))**power-(T/(3*m))**power)
    assert sqrt(F) <= result+1e-8
    if p == 1:
        assert error <= 1+log(10*(F+1))+1e-8
        assert isclose(r,fsum(i*log(2*i/(i+j)) if i else 0 for i,j in
                            zip(x+y,y+x)),abs_tol=1e-7)
    return F


def prefix(h,stop):
    w,s = literal(stop+2,h+1)
    d = list(labels(s,stop+1,h+1))
    v = list(labels(s,s[stop]+1,h))
    perm = generators(h)
    m = 2 << h
    advance = [2*perm[k%2][k//2]+k%2 for k in range(m)]
    checks = 0
    for t in sorted({1,2,3,6,13,stop}|{(1 << j)+a for j in range(3,stop.bit_length())
                                        for a in (-1,0,1) if (1<<j)+a <= stop}):
        x,y,u,c,l = ([0]*m for _ in range(5))
        for i in range(t):
            if w[i] == 2:
                x[d[i]] += 1
                u[advance[d[i]]] += 1
            else:
                y[d[i]] += 1
        for i in range(s[t]):
            k = 2*v[i]+w[i]-1
            c[k] += 1
            l[k] += int(w[i] == w[i+1])
        assert x == l
        z = [a+b for a,b in zip(x,y)]
        z[d[0]] -= 1
        z[d[t]] += 1
        assert Counter(z) == Counter(a+b for a,b in zip(u,y))
        assert all(z[advance[i]^1] == u[i]+y[i] for i in range(m))
        previous = 0
        for p in POWERS:
            F = compare(p,x,y,u,c,t,s[t])
            normalized = F*(2*m)**(p-1)/t**p
            assert previous <= normalized+1e-9
            previous = normalized
            checks += 1
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    args = parser.parse_args()
    n = metric(25 if args.extended else 10)
    m = sum(prefix(h,4096 if args.extended else 512) for h in
            range(12 if args.extended else 7))
    print(n,"scalar metric tests and",m,"finite flow comparisons.")
    print("Floating point examples illustrate the inequalities. See skew_relative.md for proofs.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
