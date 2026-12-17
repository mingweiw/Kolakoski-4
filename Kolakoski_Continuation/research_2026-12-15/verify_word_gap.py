#!/usr/bin/env python3
"""Exact finite checks for the separation between canonical and uniform word laws.

--sweep adds a Python replay of every branch of the small interval search.
"""
import argparse
import csv
import itertools
from collections import Counter
from fractions import Fraction as F

import verify_bound as search
from verify_complexity import DATA, compare, extend
from verify_renyi import direct

q = F(3, 2)
zero = F(0)
def pos(x):
    return max(zero, x)


def concentration():
    """All threshold and variance comparisons in the argument."""
    d = F(1, 20)
    l, r = F('.93'), F('1.07')
    for a, b, i, j in [(F('.5'), 1, F('.8'), l),
                       (1, F('1.5'), r, F('1.4')),
                       (F('1.5'), 3, F('1.6'), F('2.4'))]:
        for x in (i, j):
            assert (x-a)*(b-x)/(x*(b-a)) > d
    assert F('1.6')*d*(1/F('.4')+1/F('1.4')) < F(1, 3)
    assert F(2)*d < 2*l-1 and 6*d < 3-2*r
    assert d*l/(2*l-1) < F('.0541') and d*r/(3-2*r) < F('.063')
    assert 4*d*l/(2*l-1) < F('.217')
    b, c, steps = F('3.7'), F('1.07'), 5000
    A, top = 7500, F('5.1')
    cap = F('5.18')
    assert top*q**18 >= A
    assert top*(1+F(1, 1650))+F(205, 3)/q**17 < cap < q*b/c
    assert F('1.09') < q*F('3.78')/cap < 4*q/top < F('1.18')
    # Heights from the first 5.1 crossing. Sum of squares by two geometric series.
    e, h = F(1, 1650), F(205, 3*A)
    s = steps*e*e + 8*e*h + F(16, 7)*h*h
    var = F('.0021')
    assert s/(1-s) < var  # product of 1+e_i^2 minus 1
    assert var/(4*F('.09')) < F('.019')
    assert 140+8*(8+F(36, A)) < 205
    err = (F(205, 4)/(4-b)/b/steps + F(4, A) +
           F('1.18')*var/(4*c*(c-1)))
    assert err < F('.019')
    z = F('.217')
    for limit, coeff in [(F('.37'), F('.4075')), (F('.26'), F('.435'))]:
        assert cap/(top-4)*(z/b+F('.019')) < limit
        assert F(1, 2)-limit/4 == coeff
        z = F('.0541')/coeff
    print(f"Variance < {var}, conditional excess error < 19/1000, O coefficient {coeff}")


def padded():
    """Generate B_0 to B_17, with constant memory apart from the histograms."""
    res = [Counter() for _ in range(18)]
    # Cache images of chunks of even size, so no internal change of phase.
    images = {bytes(v): extend(v, 1, False) for k in range(9)
              for v in itertools.product((1, 2), repeat=k)}
    flip = bytes.maketrans(b"\1\2", b"\2\1")
    def visit(w, j):
        res[j][len(w)] += 1
        if j < len(res)-1:
            v = b"\2" + b"".join(images[w[i:i+8]] for i in range(0, len(w), 8))
            v += b"\2" if len(w)%2 else b"\1"
            if j <= 9:
                assert v == extend(w, 1, True)
            visit(v, j+1)
            visit(v.translate(flip), j+1)
    visit(b"", 0)
    with (DATA/"strong_levels.csv").open() as src:
        records = list(csv.DictReader(src))
    for j, a in enumerate(res):
        assert sum(a.values()) == 2**j
        assert sum((l+4)*m for l, m in a.items()) == 4*3**j
        assert 2*(max(a)+4) < 9*q**j
        if j:
            assert max(a) == int(records[j-1]["maximum"])
            assert min(a) == int(records[j-1]["minimum"])
    return res


def hinge(a, j, z):
    low, high = zero, zero
    for l, m in a[j].items():
        x = (l+4)/q**j
        low += m*pos(z-x)
        high += m*pos(x-z)
    return low/2**j, high/2**j


def early(a):
    assert hinge(a, 3, F(4))[0] == F(2, 27)
    for depth, coeff, expected in [(7, F(1, 2), None), (10, F('.435'), F(49261, 492075))]:
        def test(l):
            z = (l+4)/q**depth
            lo, hi = hinge(a, depth, z)
            return lo+coeff*hi, z
        value, point = min(map(test, a[depth]))
        assert value > F(1, 10) and (expected is None or expected == value)
        print(f"B_{depth}: minimum at {point} is {value}")


def mass_checks(data, write):
    records = []
    small = []
    for n, law in enumerate(direct(44), 1):
        total = sum(law.values())
        p = {(h, e): F(m, 3**h*2**e) for (h, e), m in law.items()}
        assert sum(p.values()) == 1 and sum(t*(3+e)*q**h for (h, e), t in p.items()) == n+3
        assert max([t for (h, e), t in p.items() if not e]+[0]) <= F(2, 3)
        d = sum(pos(t-F(law[h, e], total)) for (h, e), t in p.items())
        if d <= F(1, 20):
            small.append((n, d))
        for j in range(11):
            z = (n+3)/q**j
            R = {(h, e): F(2**e, 2)*F(3)**(h-j) for h, e in p}
            mu = F(total, 2*3**j)
            assert sum(p[x]*R[x] for x in p) == mu
            u = sum(p[x]*pos(1-R[x]) for x in p)
            v = sum(p[x]*pos(R[x]-1) for x in p)
            lo, hi = hinge(data, j, z)
            assert 4*u >= hi and v >= lo
            assert 2*u == hi - sum(F(3)**(i-j)*hinge(data, i, (n+3)/q**i)[1] for i in range(j))
            assert lo == sum(t*pos((3+e)*q**(h-j)-4) for (h, e), t in p.items())
            assert hi == sum(t*pos(4-(3+e)*q**(h-j)) for (h, e), t in p.items())
            if F('.8') <= mu < F('2.4'):
                records.append((n, total, j, str(mu), str(d)))
        assert len(records) == n
    assert 4*q**6-3 < 44
    assert small == [(n, zero if n <= 6 else F(4, 81)) for n in (1, 3, 6, 17, 27, 42)]
    compare(DATA/"word_gap.csv", "n,smooth,j,mu,total_variation", records, write)
    print("Distance at most 1/20 among the first 44 lengths:", small)


def tile_peaks():
    # Recover all discrepancy maxima needed for the two partial tiles.
    bound = 1
    row = {(i, ()): (2*i-3, ()) for i in (1, 2)}
    for h in range(16):
        assert len(row) == 2**(h+1)
        bound += max(abs(v[0]) for v in row.values())
        if h == 15:
            break
        new = {}
        for (digit, colors), (d, out) in row.items():
            s, other = row[digit, out]
            src = (digit,)+colors
            new[1, src] = d, (3-digit,)+out
            new[2, src] = d+s, (3-digit,)+other
        row = new
    assert bound == 82 and 22426+2*bound*550 < 205*550


def main(sweep, write):
    source, replay = DATA/"gap_bound16.csv", DATA/"gap_bound16_samples.csv"
    stats = search.run(source, replay, exact=sweep)
    assert stats == (16, 8, 550, 32768, 2965649, 2440242, 22426, 130)
    assert len(search.read(replay)) == len(search.read(source))
    tile_peaks()
    concentration()
    data = padded()
    early(data)
    mass_checks(data, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweep", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    main(args.sweep, args.write)
