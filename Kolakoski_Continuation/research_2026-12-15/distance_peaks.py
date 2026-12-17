#!/usr/bin/env python3
"""Exact checks for recurrent high total variation distances.

The band theorem uses only levels through 13 of the singleton tree.
The finer decimal for the limsup uses its checked level-30 histogram.
"""
import argparse
import csv
import gzip
from collections import Counter
from fractions import Fraction as F

from verify_complexity import DATA, compare, extend
from verify_renyi import direct

q = F(3, 2)
a, b = F('1.19'), F('1.27')
step, slope = F('.125'), F('.30')
center = F('1.23251')


def checks():
    base, cap = F('5.35'), F('5.43')
    low = q*q*(a+2-step)/cap
    high = q*q*(b+2)/base
    B, C, K = F('3.81'), F('1.05'), 5000
    assert base*q**18 > 7500
    assert base*(1+F(1, 1650))+F(205, 3)/q**17 < cap < q*B/C
    assert F('1.26') < low < high < F('1.40')
    var = F('.0021')
    err = F(205, 4)/(4-B)/B/K + F(4, 7500) + high*var/(4*C*(C-1))
    e = F('.029')
    assert err < e and var/(4*(low-1)) < e
    c = 3*(1-slope)
    margin = base-q*(b+2)
    assert margin > 0 and (c/B)*margin > q*e
    assert c/6*cap*(c*step/B+e)/(margin+q*step) < slope
    r = F('1.498')
    assert r < (3-F(1, 550))/2
    upper = (2*r-1)/(r-1)
    assert upper < F('4.01')
    density = (b/a-1)/F('4.01')/(q-1)
    assert density > F(1, 30)
    print("Conditional tail estimate and density checked. Density at least", density)


def literal():
    empty, single = [b''], [b'\1', b'\2']
    E, S = [], []
    for i in range(14):
        if i:
            empty = [extend(w, c, True) for w in empty for c in (1, 2)]
            single = [extend(w, c, True) for w in single for c in (1, 2)]
        E.append(Counter(map(len, empty)))
        S.append(Counter(map(len, single)))
    for n, law in enumerate(direct(38), 1):
        for j in range(1, 10):
            m = F(sum(law.values()), 3**j)
            z = (n+3)/q**j
            u = sum(F(count, 2**e*3**h)*max(0, 1-F(2**e)*F(3)**(h-j))
                    for (h, e), count in law.items())
            tails = [sum(c*max(0, l+4-(n+3)) for l, c in E[i].items())
                     for i in range(j)]
            T = F(sum(tails), 3**j)
            T2 = F(sum(tails[:-1]), 3**j)
            f = F(sum(c*max(0, n-1-l) for l, c in E[j].items()), 3**j)
            far = F(sum(c*max(0, n-1-l) for layer in E[j+1:]
                        for l, c in layer.items()), 3**j)
            assert min(E[-1]) >= n-1
            assert m == z-2+T+f+far
            assert u == F(sum(c*max(0, l+4-(n+3)) for l, c in S[j-1].items()),
                          2*3**j)-T2
            if 1 <= m <= 2:
                v = F(2*sum(c*max(0, n-1-l) for l, c in E[j].items()),
                      3**j)+far
                d = sum(max(0, F(count, sum(law.values()))-F(count, 2**e*3**h))
                        for (h, e), count in law.items())
                assert m*d == (2-m)*(m-1+u)+(m-1)*v
    print("Both finite identities checked on 342 choices of length and scale")
    return S[13]


def load():
    tab = Counter()
    with gzip.open(DATA/'single_hist.csv.gz', 'rt') as file:
        src = csv.reader(file)
        assert next(src) == ['j', 'length', 'words']
        for j, l, c in src:
            if j == '30':
                assert int(c) > 0 and int(l) not in tab
                tab[int(l)] = int(c)
    return tab


def peak(k, bins):
    assert sum(bins.values()) == 2**(k+1)
    assert sum((l+4)*w for l, w in bins.items()) == 10*3**k

    def upper(z):
        x = z*q**(k+1)
        n, d = x.numerator, x.denominator
        count = mass = 0
        for l, w in bins.items():
            if (l+4)*d >= n:
                count += w
                mass += (l+4)*w
        return F(mass*d-count*n, 6*3**k*d), F(count, 2**(k+2))

    lo, p = upper(2+b)
    secant = (upper(2+b-step)[0]-lo)/step
    assert p >= slope and secant > F(1, 3)

    # Two affine minorants and concavity after multiplying by (2-m)/m.
    for left, point, right in [(a, F('1.2'), F('1.23')),
                               (F('1.23'), F('1.25'), b)]:
        u, v = upper(2+point)
        assert u+v*point-1 < 0
        for m in (left, right):
            assert (2-m)/m*(m-1+u+v*(point-m)) > F(1, 5)

    hinge = upper(2+center)[0]
    lower = (2-center)/center*(center-1+hinge)
    assert lower > F('.20101')
    print(f"height {k} gives {lower}, about {float(lower):.13f}")
    return [k, p, secant, center, hinge, lower]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--write', action='store_true')
    opts = ap.parse_args()
    if not __debug__:
        raise SystemExit('remove -O')
    checks()
    data = [peak(13, literal()), peak(30, load())]
    compare(DATA/'distance_peaks.csv', 'k,tail_slope,secant,m,hinge_over_three,lower',
            data, opts.write)
