#!/usr/bin/env python3
"""Rational potential checks for the two consecutive orientations in bellman.md."""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import ceil, floor

from verify_complexity import DATA, SCALE, compare, log_bounds, rows
from growth import Q, price

RHO = F(2, 3)
# h, input Q, reciprocal of r, K, U, coefficients A,B,C,D in thousandths.
TESTS = [(12, 240, 720, F(181, 100), F(121, 100), (-414, 739, -228, -446)),
         (33, 8192, 32000, F(1), F(2, 3), (-507, 423, -317, -141))]


def det(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            -a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def corners(K, U):
    """Intersect triples of faces on both sides of u=y."""
    for orientation in (-1, 1):
        faces = [(-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, -1, 0),
                 (1, 0, 0, U), (0, 1, 0, 1), (0, 0, 1, 1),
                 (1, 1, 0, K), (RHO, RHO, 1, K),
                 (orientation, -orientation, 0, 0)]
        seen = set()
        for eq in combinations(faces, 3):
            a, b, c, v = zip(*eq)
            m = det(a, b, c)
            if not m:
                continue
            u, y, z = (F(det(*x), m) for x in ((v, b, c), (a, v, c), (a, b, v)))
            if all(i*u+j*y+k*z <= h for i, j, k, h in faces):
                seen.add((u, y, z))
        assert len(seen) >= 4
        yield from sorted(seen)


def prove(h, q, den, K, U, coefficients, beta):
    r = F(1, den)
    # Last-color bound on all sufficiently high seed-2 tiles, iterated twice.
    bound = F(1, 3*q)
    for _ in range(2):
        bound = min(bound, beta/(3*(Q*(1-bound))**h))
    assert bound <= r < F(1, 100)
    a = Q*(1-r)
    k0 = beta/(3*r*a**h*(1-a**(-h-1)))
    assert K >= (1+r)*k0+r/(1-r) and U >= max(k0/a, RHO*K)
    A, B, C, D = (F(i, 1000) for i in coefficients)
    assert A < 0 < B and C <= 0 and D <= 0
    assert 1+RHO**2*A-B >= 0   # separate convex pieces
    shift = -A*U**2-C*U-D
    maximum = shift+B

    def W(u, y):
        x = shift+A*u*u+B*y*y+C*u+D*y
        assert 0 <= x <= maximum
        return x

    points = list(corners(K, U))
    gain = max(y*y+(W(RHO*(u+y), z)+W(RHO*abs(u-y), z))/2-W(u, y)
               for u, y, z in points)
    # Correct the first coordinate, the use of a common second coordinate,
    # and the change in the sign weights in that order.
    e1 = (2*abs(A)*U+abs(C))*RHO*K*r/(1-r)
    e2 = B*(r/(1-r))**2
    e3 = maximum*((1-r)**-2-1)
    result = gain+e1+e2+e3
    assert 0 < result < 1
    return len(set(points)), gain, e1, e2, e3, result


def certified(test, row):
    h, q, den, K, U, coefs = test
    assert int(row["base_q"]) <= q and int(row["h"]) == h
    beta, _ = price(row)
    size, gain, e1, e2, e3, theta = prove(*test, beta)
    r = F(1, den)
    loq, _ = log_bounds(Q)
    _, hi2 = log_bounds(F(2))

    def enough(i):
        u = F(i, SCALE)
        assert 0 < u <= 2
        b = u*(u+1)/2*r*r + r**4*(5-3*r*r)/(1-r*r)**2
        return u*loq-hi2 >= theta*b

    lo, hi = SCALE, 2*SCALE
    assert not enough(lo) and enough(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    assert enough(hi) and not enough(hi-1)
    v = theta*r*r/(1-r)
    assert 0 < v < F(1, 1000)
    # log(1+x) <= x, exp(-x) >= 1-x.
    low, high = Q*(1-v/2)-1, Q/(1-v/2)-1
    print(f"h={h}, Q={q}, r=1/{den}, {size} vertices, "
          f"factor <= {ceil(theta*10**9)}/1e9, "
          f"exponent <= {hi+SCALE}/1e15")
    return [h, q, den, size]+[ceil(z*10**9) for z in (gain, e1, e2, e3, theta)]+[
        hi+SCALE, ceil(SCALE*v/2), floor(SCALE*low), ceil(SCALE*high)]


def run(data, write):
    scalar = {int(r["q"]) for r in rows(data/"slope_summary.csv")}
    stack = {}
    for r in rows(data/"fixed_summary.csv"):
        if r["mode"] == "final_fixed":
            scalar.add(int(r["q"]))
        if r["mode"] == "stack_fixed":
            stack[int(r["h"])] = r
    records = [certified(t, stack[t[0]]) for t in TESTS if t[0] in stack and t[1] in scalar]
    assert records
    fields = ("h,scalar_q,r_den,vertices,gain_x1e9,coord_error_x1e9,pair_error_x1e9,"
              "tilt_error_x1e9,factor_x1e9,exponent_upper_x1e15,J_upper_x1e15,"
              "twos_lo_if_tests_x1e15,twos_hi_if_tests_x1e15")
    compare(data/"bellman.csv", fields, records, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(DATA, parser.parse_args().write)
