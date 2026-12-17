#!/usr/bin/env python3
"""Certify affine intervals and the sharp continuous envelope of smooth complexity."""
import argparse
from fractions import Fraction as F
from math import ceil, floor, isqrt
from verify_complexity import DATA, compare, rows
from verify_dilation import GLO, GHI, GRID, logs

Q = F(3, 2)
YMIN, YMAX = F(4, 5), F(59, 50)
L30, H30 = F(87, 100), F(1107, 1000)
V, W = F(233, 100000), F(1, 100000)
G0, G1 = F(GLO, GRID), F(GHI, GRID)
D0, D1 = G0-1, G1-1
H = F(109854, 100000)
ACC = 10**18


def start():
    records = list(rows(DATA/"strong_levels.csv"))
    row = records[30]
    assert int(row["j"]) == 30
    a, b = int(row["minimum"])+4, int(row["maximum"])+4
    for r in records[:31]:
        j = int(r["j"])
        z = 6*Q**j
        assert L30*z <= int(r["minimum"])+4 <= z <= int(r["maximum"])+4 <= H30*z
    count = int(row["words"])
    assert count == 2**31
    s2 = int(row["squares"]) + 8*int(row["mass"]) + 16*count
    variance = s2/(count*z*z)-1
    assert 0 < variance <= V-W
    return a, b, variance


def rates():
    # (q, C) means q*abs(delta) <= length+C.
    for r in rows(DATA/"slope_summary.csv"):
        if int(r["h"]) == 28:
            yield int(r["q"]), int(r["interval_error_xq"])
    for r in rows(DATA/"fixed_summary.csv"):
        if r["mode"] == "final_fixed" and int(r["h"]) > 28:
            q = int(r["q"])
            yield q, int(r["complete_error_xq"])+q*int(r["boundary_error_ceil"])


def supports(active, a, b):
    j = 30
    variance = 0
    # In the shifted lengths T, the error term uses C-4.
    p, q = 6*3**j, 2**j
    while True:
        assert 4*p <= 5*a*q <= 5*p <= 5*b*q and 50*b*q <= 59*p
        assert b >= a > 0
        s = min(F(a+c-4, 3*u*a) for u, c in active)
        inc = ceil(ACC*YMAX**2*s*s)
        x = max(-((c-4-(3*u-1)*a)//(2*u)) for u, c in active)
        y = min(((3*u+1)*b+c-4)//(2*u) for u, c in active)
        if 4*3*p > 5*x*2*q or 50*y*2*q > 59*3*p or variance+inc > ACC*W:
            break
        j += 1
        a, b = x, y
        variance += inc
        p, q = 3*p, 2*q
    return j, a, b, variance


def root_up(x):
    r = isqrt(ACC*ACC*x.numerator//x.denominator)
    if r*r < ACC*ACC*x:
        r += 1
    assert F(r-1, ACC)**2 < x <= F(r, ACC)**2
    return F(r, ACC)


def upper(y):
    # Upper bound on 3y - 2 + E |A_j-y| at a mesh point.
    v = root_up((1-y)**2+V)
    if y < L30:
        v = min(v, 1-y+W/(2*(L30-y)))
    if y > H30:
        v = min(v, y-1+W/(2*(y-H30)))
    return 3*y-2+v


def power_lower(x):
    # Cubic Taylor polynomial about one. The fourth derivative is positive.
    z = x-1
    v = 1+min(D0*z, D1*z)+D0*(D0-1)*z*z/2
    v += min(D0*(D0-1)*(D1-2)*z**3, D1*(D1-1)*(D0-2)*z**3)/6
    assert v > 0
    return v


def envelope():
    t0, t1 = 2*D0/G0, 2*D1/G1
    assert 1 < t0 < t1 < 2
    assert YMAX < Q/t1 < Q/t0 < Q*YMIN
    assert logs(H)[1] < D0*logs(t0)[0] + logs(2-t1)[0]
    # The logarithm of t/6 is negative.
    lo = D1*logs(t0/6)[0]+logs(2-t1)[0]
    hi = D0*logs(t1/6)[1]+logs(2-t0)[1]
    assert logs(F(5135232765268, 10**14))[1] < lo < hi < logs(F(5135232765269, 10**14))[0]
    mesh = 500
    first = int(YMIN*mesh)
    last = int(YMAX*mesh)
    assert F(first, mesh) == YMIN and F(last, mesh) == YMAX
    margin = F(1)
    for i in range(first, last):
        a, b = F(i, mesh), F(i+1, mesh)
        c = (a+b)/2
        for x in (a, b):
            factor = c+min(G0*(x-c), G1*(x-c))
            assert factor > 0
            # Lower bound on the tangent to H*y^gamma at c.
            tangent = H*power_lower(c)*factor
            gap = tangent-upper(x)
            assert gap > 0, (i, x, float(gap))
            margin = min(margin, gap)
    print("Sharp continuous constant in (0.05135232765268, 0.05135232765269)")
    print(f"{last-first} chord tests passed, minimum tangent margin > {floor(margin*10**7)-1}/10^7")


def sample(j):
    scale = 6*Q**j
    left = ceil(YMAX*scale)-3
    right = floor(Q*YMIN*scale)-3
    if right < left:
        return None
    n = (left+right)//2
    count = (2**(j+2))*(n+3)-6*3**(j+1)
    assert count > 0
    return [j, left, right, n, count]


def check_samples(samples):
    # Sum the original hinge counts from the saved generation totals.
    levels = list(rows(DATA/"strong_levels.csv"))
    for j, left, right, n, count in samples:
        if j >= 30:
            continue
        assert int(levels[j]["maximum"])+4 <= left+3 <= right+3 <= int(levels[j+1]["minimum"])+4
        for x in (left, right, n):
            p = 2*x+sum(int(r["words"])*(x-1)-int(r["mass"]) for r in levels[:j+1])
            assert p == count+(x-n)*2**(j+2)


def run(write):
    envelope()
    a, b, v = start()
    bound = []
    active = []
    for pair in rates():
        active.append(pair)
        j, lo, hi, err = supports(active, a, b)
        assert j >= 1560
        n = floor(YMIN*6*Q**j)-3
        print(f"Q={pair[0]}: support and second moment through j={j}, "
              f"envelope through a {len(str(n))}-digit length, "
              f"increment <= {err}/10^18")
        bound.append([pair[0], j, err, n])
    assert bound and v < V
    choices = set(range(31)) | {50, 100, 200, 500, 1000, 1500}
    for _, j, _, n in bound:
        choices.add(j-1)
    samples = [s for j in sorted(choices) if (s := sample(j)) is not None]
    check_samples(samples)
    compare(DATA/"affine.csv", "j,first_n,last_n,example_n,example_count", samples, write)
    compare(DATA/"envelope.csv", "q,j,variance_increment_upper_x1e18,last_n", bound, write)


if __name__ == "__main__":
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--write", action="store_true")
    run(options.parse_args().write)
