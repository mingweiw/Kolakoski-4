#!/usr/bin/env python3
"""Check the uniform endpoint bounds using literal sites and forward color changes."""
import argparse
import csv
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path
import subprocess

DATA = Path(__file__).resolve().parent / "data"
B = 1 << 28
Q = 1 << 40
LOW = (4, 8, 12, 14, 16)
DUAL = {(8, 12): 48, (12, 17): 48, (15, 19): 48, (16, 20): 48,
        (16, 22): 48, (17, 23): 48, (18, 26): 56, (18, 27): 64}


def read(directory, name):
    with (directory / (name + ".csv")).open() as f:
        rows = csv.reader(f)
        next(rows)
        return [tuple(map(int, r)) for r in rows]


@lru_cache(None)
def cost(x):
    """Approximate x log2(x) with 40 fractional bits by decimal logarithms."""
    if not x:
        return 0
    if x & (x-1) == 0:
        return Q*x*(x.bit_length()-1)
    with localcontext() as ctx:
        ctx.prec = 60
        y = Q*Decimal(x).ln()/Decimal(2).ln()
        assert int(y)+Decimal('1e-35') < y < int(y)+1-Decimal('1e-35')
        return x*int(y)


def binary(x, y):
    return cost(x+y)-cost(x)-cost(y)


def literal(m, f, entropy_only=False):
    # Two populations marked by the first side. Rebuild the word
    # between the left and right cuts backwards, starting at the right.
    paths = [(1, 0), (0, 1)]
    between = []
    for t in range(m):
        c = 1 + ((f >> t) & 1)
        reverse = []
        for d in reversed(between):
            c = 3-c
            reverse.extend([c]*d)
        between = [3-c] + reverse[::-1]
        assert len(between) == len(paths)-1
        previous = paths
        paths = [(0, 0)]*(2+sum(between))
        start = 0
        for d, (x, y) in zip(between+[0], previous):
            for j in (start, start+1):
                p, q = paths[j]
                paths[j] = (p+x, q+y)
            start += d
    assert sum(x+y for x, y in paths) == 2**(m+1)
    assert all(x*v >= u*y for (x, y), (u, v) in zip(paths, paths[1:]))
    if entropy_only:
        return (m+1)*B - sum(cost(x+y) for x,y in paths)/(2**(m+1)*(Q//B))
    # Difference of the two full entropies. For the loss, merge
    # vectors directly, avoiding the marginal formula in C++.
    gain = Q*2**(m+1) - sum(cost(x+y) for x, y in paths) + \
           2*sum(cost(x+y) for x, y in previous)
    loss = 0
    for i, (x, y) in enumerate(paths):
        for u, v in paths[max(i-2, 0):i]:
            if u*y != v*x:
                loss += binary(x+u, y+v)-binary(x, y)-binary(u, v)
    return len(paths), gain, loss


def small(m):
    # In these test ranges every binary_log enclosure has width one.
    n = 2**(m+1)
    d = n*Q//B
    for f in range(2**m):
        length, g, e = literal(m, f)
        yield (m, f, length, g//d, e//d, (g-e-9*n)//d, -((-g-n)//d))


def advance(w, a):
    if not w:
        return ()
    c, rest = w[0], w[1:]
    for _ in range(a):
        rest = advance(rest, c)
    return (3-c,) + rest


def successors(h):
    # Fill the inverse permutation by advancing every word. Use
    # the two actual moves on each one-bit extension separately.
    inverse = [{}, {}]
    for f in range(2**h):
        w = tuple(1+((f >> k) & 1) for k in range(h))
        for b in (0, 1):
            u = advance(w, 2-b)
            j = sum((d-1) << k for k, d in enumerate(u))
            assert j not in inverse[b]
            inverse[b][j] = f
    return [(f//2, inverse[f & 1][f//2]) for f in range(2**(h+1))]


def summary(values):
    lo, hi = map(list, zip(*values))
    return (min(lo), max(hi), lo.index(min(lo)), hi.index(max(hi)), sum(lo), sum(hi))


def replay(m, h, reward, expected, means):
    pairs = successors(h)
    size = 1 << h
    # Do not normalize. Python integers have arbitrary precision.
    v = [(0, 0)]*size
    for t, target in enumerate(expected, 1):
        new = []
        diff = []
        for i, (v0, v1) in enumerate(v):
            l, u = reward[i % (2**m)]
            candidates = [(v[j][0]+v[k][0], v[j][1]+v[k][1])
                          for j, k in (pairs[i], pairs[i+size])]
            low = l+min(a//2 for a, b in candidates)
            high = u+max((b+1)//2 for a, b in candidates)
            new.append((low, high))
            diff.append((low-v0, high-v1))
        assert (m, h, t, *summary(diff)) == target
        v = new
    v = reward
    for k in range(m, h+1):
        assert (m, k, 2**k, *summary(v)) == means[m, k]
        if k < h:
            v = [((v[j][0]+v[z][0])//2, (v[j][1]+v[z][1]+1)//2)
                 for j, z in successors(k)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--binary", type=Path)
    args = parser.parse_args()
    assert __debug__
    profiles = read(args.data, "walk_profiles")
    bounds = read(args.data, "walk_limits")
    trial = read(args.data, "walk_dual")
    spread = read(args.data, "walk_spread")
    assert [r[0] for r in spread] == list(range(1, 19))
    for n, size, l, u, il, iu in spread:
        assert size == 1 << (n-1) and 0 <= il < size and 0 <= iu < size
        assert 0 < l <= u <= n*B
        assert -0.001 <= literal(n-1, il, True)-l <= 1.01
        assert -0.001 <= u-literal(n-1, iu, True) <= 1.01
        if n <= (12 if args.extended else 8):
            assert all(l-0.001 <= literal(n-1, f, True) <= u+0.001 for f in range(size))
    assert spread[-1][2:4] == (2691331238, 2966966896)
    assert [r[:2] for r in bounds] == [(m, h) for m in LOW for h in range(m, 24)]
    assert [r[:3] for r in trial] == [(m, h, t) for (m, h), steps in DUAL.items()
                                      for t in range(1, steps+1)]
    means = {r[:2]: r for r in bounds}
    results = {s: [r for r in trial if r[:2] == s] for s in DUAL}
    for m, h, k, lo, hi, i, j, a, b in bounds + trial:
        assert -5*B <= lo <= hi <= B+1 and 0 <= i < 2**h and 0 <= j < 2**h
        assert 2**h*lo <= a and b <= 2**h*hi
    for m, h, k, lo, hi, i, j, a, b in bounds:
        assert k == 2**h and a <= b
        if h > m:
            r = means[m, h-1]
            assert lo >= r[3] and hi <= r[4]
            assert 0 <= 2*r[-2]-a <= k//2 and 0 <= b-2*r[-1] <= k//2
    for (m, h), rows in results.items():
        for t, row in enumerate(rows, 1):
            k = m+t-1
            if k <= h and (m, k) in means:
                # Before the hidden bit can affect any reward, the
                # differences agree with simple averaging up to rounding.
                for i in (3, 4):
                    assert abs(row[i]-means[m, k][i]) <= 2*t
        for slot in (0, 1):
            f = rows[0][5+slot]
            assert f < 2**m
            _, g, e = literal(m, f)
            value = (g-e if not slot else g)/(Q//B)/2**(m+1)
            assert -0.001 <= (value-rows[0][3+slot])*(1-2*slot) < 11
    for m in ((4, 8, 12) if args.extended else (4, 8)):
        rows = list(small(m))
        reward = [r[-2:] for r in rows]
        assert summary(reward) == means[m, m][3:]
        if m == 8:
            assert sorted(profiles) == rows
            replay(8, 12, reward, results[8, 12], means)
    if args.binary:
        for name, command, expected in (
            ("profiles", [8, 8, "--profiles"], profiles),
            ("averages", [8, 23], [r for r in bounds if r[0] == 8]),
            ("dual", [8, 12, "--dual", 48], results[8, 12]),
            ("ordered", [8, 12, "--ordered", 48], results[8, 12]),
        ):
            lines = subprocess.check_output([str(args.binary.resolve()), *map(str, command)],
                                            text=True).splitlines()
            assert [tuple(map(int, r.split(","))) for r in lines[1:]] == expected, name
    last = results[18, 27][-1]
    width = sum(r[4]-r[3] for r in results[18, 27][:-1])
    assert (*last[3:5], width) == (143425262, 143657439, 55570690)
    assert width*100 < 21*B
    # Rational checks on the printed decimal endpoints. The logarithm
    # bounds use a positive series with a geometric remainder.
    from fractions import Fraction
    from verify_complexity import log_bounds
    tr, tr_hi = log_bounds(Fraction(2))
    zlo, _ = log_bounds(Fraction("1.499984389662743"))
    _, zhi = log_bounds(Fraction("1.500015600271525"))
    assert 53430*B < last[3]*100000 <= last[4]*100000 < 53517*B
    assert 10000*last[3]*tr > 9133*B*zhi
    assert 10000*last[4]*tr_hi < 9149*B*zlo
    assert spread[-1][2]*100000 >= 1002599*B
    assert spread[-1][3]*100000 <= 1105282*B
    print("Literal profiles, averaged columns and 48 steps at height 12 agree.")
    print("Final certified bounds in bits", last[3:5], "over", B)


if __name__ == "__main__":
    main()
