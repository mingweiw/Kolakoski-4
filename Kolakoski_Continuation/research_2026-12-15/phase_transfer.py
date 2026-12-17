#!/usr/bin/env python3
"""Exact algebra for the energy comparison between successive phase graphs.

In a term (j,w), w acts by matrix multiplication, rightmost letter first,
on the arbitrary vector x_j. The three letters are 0 (F), 1 (Y), -1 (Y*).
Only F x_1 = -x_1 is imposed on the source vectors. No dimension or finite
permutation representation is involved.
"""
from fractions import Fraction as Q


class Vector(dict):
    """Linear combination of formal vector terms."""

    def __add__(self, other):
        terms = Vector(self)
        for k, b in other.items():
            terms[k] = terms.get(k, 0)+b
            if not terms[k]:
                del terms[k]
        return terms

    def __rmul__(self, scalar):
        return Vector((k, scalar*b) for k, b in self.items() if scalar*b)

    def __sub__(self, other):
        return self + (-1)*other


def unit(j, w=()):
    return Vector({(j, w): 1})


def left(v, g):
    """Act on a single coordinate at the base of the two splittings."""
    out = Vector()
    for (j, w), b in v.items():
        if w and w[0] == -g:
            w = w[1:]
        elif j == 1 and g == 0 and not w:
            b = -b
        else:
            w = (g,)+w
        out[j, w] = b
    return out


def flip(x):
    m = len(x)//2
    if m:
        return x[m:]+x[:m]
    return [left(x[0], 0)]


def shift(x, sign=1):
    m = len(x)//2
    if not m:
        return [left(x[0], sign)]
    a, b = x[:m], x[m:]
    if sign == 1:
        return shift(flip(a))+shift(shift(flip(b)))
    return flip(shift(a, -1))+flip(shift(shift(b, -1), -1))


def add(x, y, c=1):
    assert len(x) == len(y)
    return [v+c*w for v, w in zip(x, y)]


def lift(a, s):
    # (a+(1+Y)s, (1+Y)a+(1+Y^2)s)
    u = add(a, s)
    return add(u, shift(s))+add(add(u, shift(a)), shift(shift(s)))


def words(radius):
    layer = [()]
    yield ()
    for _ in range(radius):
        layer = [w+(e,) for w in layer for e in (-1, 0, 1) if not w or w[-1] != -e]
        yield from (w for w in layer if w[0] != 0)


def features(x, radius):
    for w in words(radius):
        t = x
        for e in reversed(w):
            t = flip(t) if e == 0 else shift(t, e)
        yield from t


def transfer(radius, beta=Q(1, 3)):
    """Lower feature vectors and both coordinates of the upper features."""
    a = lift([unit(0)], [unit(1)])
    p = lift(a, [unit(2), (-1)*unit(2)])
    # Replace the lower vector w by w-beta P(I-Y*)a before taking its gradient.
    d = add(a, shift(a, -1), -1)
    twice = add(d, flip(d))
    b = add(a, add(twice, shift(twice), -1), -beta/2)
    high = list(features(p, radius))
    low = list(features(b, radius))
    assert len(high) == 2*len(low)
    return low, high[::2], high[1::2]


def inner(x, y):
    """Canonicalize <u x_i, v x_j> for the real inner product."""
    i, u = x
    j, v = y
    k = 0
    while k < min(len(u), len(v)) and u[k] == v[k]:
        k += 1
    w = tuple(-e for e in reversed(u[k:]))+v[k:]
    sign = 1
    if i == 1 and w and w[0] == 0:
        w, sign = w[1:], -sign
    if j == 1 and w and w[-1] == 0:
        w, sign = w[:-1], -sign
    reverse = tuple(-e for e in reversed(w))
    return min((i, w, j), (j, reverse, i)), sign
