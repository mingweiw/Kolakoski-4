#!/usr/bin/env python3
"""Integer checks for the stronger lower bound from the two-word test."""
from fractions import Fraction as F


def log_bounds(q, n=20):
    """For q>=1, use log q = 2 atanh((q-1)/(q+1))."""
    assert q >= 1
    x = (q-1)/(q+1)
    s = 2*sum(x**(2*i+1)/(2*i+1) for i in range(n))
    return s, s+2*x**(2*n+1)/((2*n+1)*(1-x*x))


def lower(q):
    return log_bounds(q)[0]


def upper(q):
    return log_bounds(q)[1]


def right_key(key, d):
    # Directly expand one child and collect the parities across its exit.
    w = [1+(key & 1)]
    answer = key & 1
    for i in range(1, d+1):
        bit = (key >> i) & 1
        answer |= (bit ^ (len(w) & 1)) << i
        if i < d:
            out = []
            for length in w:
                out += [1+bit]*length
                bit ^= 1
            w = out
    return answer


def certificate(d=12, steps=80):
    # Multiplying the nonlinear map by 20 removes its only denominator.
    size = 2 << d
    adj = [right_key(k, d) for k in range(size)]
    assert sorted(adj) == list(range(size))
    def transform(w):
        y = [0]*(size*2)
        for k, a in enumerate(w):
            b = w[adj[k]]
            y[2*k] = 20*a
            y[2*k+1] = 20*(a+b)-(7*min(a,b) if k & 1 else 0)
        return [max(v,x) for v,x in zip(y[:size],y[size:])]
    w = [1]*size
    for _ in range(steps):
        w = transform(w)
    assert 0 < min(w) and max(w) < 92*min(w)
    g = transform(w)
    assert all(y*10000 <= 20*14154*x for y,x in zip(g,w))
    print(f"{size:,} integer weights, {2*size:,} possible continuations. "
          f"Growth at most 14154/10000, ratio below 92.")


def verify():
    q, r, l = F(3,2), F(1199,800), F(53,40)
    assert 1 < l and 1+l < l**3 and l**2 < 2
    assert 1-(r-1)*(1-1/l) < F(22,25)
    assert (q-r)/r == F(1,1199)
    target = upper(F(40,13))*F(120,1199)
    for cost in (upper(F(22,25)*2/r)/16, upper(2/r)/31):
        assert lower(r/l)-cost > target
    certificate()
    assert F(15557,800)/(F(1201,800)-1)+8191 < 8232
    a = lower(r/F(14154,10000))
    b = upper(F(20,13))
    c = upper(F(1201,1199))+upper(F(2))*20/10000
    assert 8232*92 < 2**20
    assert a > c+F(150,1199)*b
    assert a > F(132,1000)*b
    assert 2*F(132,1000)*F(1199,1200) > F(13,50)
    print("Verified both finite costs and the one-height limiting comparison.")


if __name__ == "__main__":
    verify()
