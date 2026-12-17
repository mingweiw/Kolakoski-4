#!/usr/bin/env python3
"""Small finite checks and rational enclosures for log_spread.md."""
import argparse
from fractions import Fraction as F
from math import ceil, floor, factorial

from verify_complexity import log_bounds
from verify_observations import word_and_integral
from verify_unbounded import direct


def numbers():
    a = 2048
    lo2, hi2 = log_bounds(F(2))
    p, q = log_bounds(F(3, 2))
    unit = 10**12
    u, v = F(floor(unit*p/hi2), unit), F(ceil(unit*q/lo2), unit)
    assert F(1, 2) < u < v < 1

    def log(x):
        k = 0
        while x > 2:
            x /= 2
            k += 1
        l, r = log_bounds(x)
        return k*lo2+l, k*hi2+r

    # The discarded Gaussian series has ratios no larger than exp(-14).
    e2 = sum(F(2**j, factorial(j)) for j in range(18))
    theta = 1 + 2*(1/e2 + e2**-4 + e2**-9/(1-e2**-7))
    assert theta < F(1272, 1000)
    assert 1+2*F(4+2, 100) == F(112, 100)
    lower = log(F(a))[0]+(1+1/v)*log(1+u)[0]-(1+1/(a*u))*log(1+a*v)[1]
    upper = log(F(a))[1]+(1+1/u)*log(1+v)[1]-(1+1/(a*v))*log(1+a*u)[0]
    assert 0 < lower < upper
    logu = log(F(1272, 1000))
    x = ((1-F(9, a))*lo2-logu[1])/(2*upper)
    y = ((1-F(9, a))*hi2-logu[0])/(2*lower)
    assert F(126455, 10**6) < x < y < F(126456, 10**6)
    print("Certified variance coefficient between 0.126455 and 0.126456")


def averages(d):
    n = 1 << d
    _, s = word_and_integral(2*n+10)
    f = [2*s[x]-3*x for x in range(n)]
    cs = [0]
    for v in f+f:
        cs.append(cs[-1]+v)
    p = []
    scale = []
    for j in range(d+1):
        w = 1 << j
        averages = [(cs[x+w]-cs[x])*(n//w) for x in range(0, n, w)]
        p.append([averages[x//w] for x in range(n)])
        moving = [(cs[x+w]-cs[x])*(n//w) for x in range(n)]
        assert sum(moving) == sum(p[j]) == sum(f)*n
        assert sum(x*x for x in moving) <= n*n*sum(x*x for x in f)
        if j:
            scale.append(sum((x-y)**2 for x, y in zip(p[j-1], p[j])))
    for k in range(d):
        for j in range(k+1, d+1):
            assert sum((x-y)**2 for x, y in zip(p[k], p[j])) == sum(scale[k:j])
    print(f"All dyadic difference norm identities through length {n}")


def coverage(depth):
    w, s = word_and_integral(2**(depth+2))
    for n in range(1, depth):
        words = set()
        for x in range(0, 2**(depth+1), 31):
            start, end = x, x+(1 << n)
            source = w[start:end]
            levels = []
            for _ in range(3*n):
                a, b = start, end
                # Last parent cut at or before a, first at or after b.
                from bisect import bisect_right, bisect_left
                start = bisect_right(s, a)-1
                end = bisect_left(s, b)
                levels.append((2-start%2, a-s[start], s[end]-b))
                assert levels[-1][1] in (0, 1) and levels[-1][2] in (0, 1)
            assert end-start <= 8
            word = w[start:end]
            words.add((tuple(levels), bytes(word)))
            for i, left, right in levels[::-1]:
                out = b"".join(bytes([i if k%2 == 0 else 3-i])*z for k, z in enumerate(word))
                word = out[left:len(out)-right]
            assert word == source
        assert len(words) <= 1 << (9*n+9)
    print(f"Literal covering encodings checked through length {1 << (depth-1)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    extended = parser.parse_args().extended
    numbers()
    averages(13 if extended else 10)
    coverage(11 if extended else 8)
    print("Orientation records checked at", direct(10 if extended else 7, 5, 403), "starts")
