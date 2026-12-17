#!/usr/bin/env python3
"""Check conditional convex order and the feedback inequality on finite trees."""
import argparse
from fractions import Fraction as Q

from verify_complexity import extend


def layers(depth):
    # At depth n store the length at n+1. Its final color is immaterial.
    frontier = [b"\x02"]
    out = []
    for j in range(depth+1):
        out.append([sum(v) for v in frontier])
        if j < depth:
            frontier = [extend(v, c) for v in frontier for c in (1, 2)]
    return out


def verify_conditional(depth):
    lengths = layers(depth)
    reference = [b"\x01", b"\x02"]
    checked = 0
    for k in range(1, depth+1):
        # The two possible hidden seeds, each followed by k-1 fair colors.
        fair = sorted(map(sum, reference))
        size = 1 << k
        assert len(fair) == size and sum(fair) == 3**k
        for j in range(depth+1-k):
            for i, width in enumerate(lengths[j]):
                a = sorted(lengths[j+k][i*size:(i+1)*size])
                gap = 0
                for x, y in zip(a, fair, strict=True):
                    gap += x-width*y
                    # Sum of smallest m ratios is at least the sum for
                    # a fair seed, with equality on the whole list.
                    assert gap >= 0
                assert gap == 0
                checked += 1
        if k < depth:
            reference = [extend(v, c) for v in reference for c in (1, 2)]
    print(f"{checked:,} conditional convex-order and mean comparisons through depth {depth}")


def gradient(t, x):
    return max(t-1, min(t, x))


def cost(t, x):
    f = gradient(t, x)
    return x*f-f*f/2


def verify_steering():
    # An exact test with an interior corner, including both boundary orders.
    def pressure(t):
        return max(t/4, 3*t/4-Q(1, 4))

    grid = [Q(i, 4) for i in range(5)]
    count = 0
    for t in grid:
        for v in grid:
            if not all(pressure(p) >= pressure(t)+v*(p-t) for p in grid):
                continue
            for x in grid:
                f = gradient(t, x-v)
                p = t-f
                assert 0 <= p <= 1 and 0 <= cost(t, x-v) <= f*(x-v)
                for y in grid:
                    assert p*y-pressure(p) <= t*y-pressure(t)-f*(y-v)
                    for k in range(2, 33):
                        j = k*(k-1)//2
                        z = (j*x+k*y)/(j+k)
                        lhs = (j+k)*cost(t, z-v)-j*cost(t, x-v)
                        # Lipschitz derivative gives this sharper error.
                        assert lhs <= k*f*(y-v)+k*k*(y-x)**2/(2*(j+k))
                        count += 1
    print(f"{count:,} rational supporting and potential inequalities")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("remove -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=12)
    options = parser.parse_args()
    verify_conditional(options.depth)
    verify_steering()
