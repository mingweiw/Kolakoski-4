#!/usr/bin/env python3
"""Integer tests for the finite discrepancy code and rational bounds for its constant."""
import argparse
from fractions import Fraction as F
from math import ceil, floor

from verify_complexity import log_bounds
from verify_observations import word_and_integral


def constants():
    a = 24
    scale = 10**14
    lo2, hi2 = log_bounds(F(2))
    loq, hiq = log_bounds(F(3, 2))
    u = F(floor(scale*loq/hi2), scale)
    v = F(ceil(scale*hiq/lo2), scale)
    assert 0 < u < v
    # log(x) from log(x / 2^k). Avoid slow convergence at large x.
    def log(x):
        k = 0
        while x > 2:
            x /= 2
            k += 1
        p, q = log_bounds(x)
        return k*lo2+p, k*hi2+q

    al, ah = log(F(a))
    dl = al+(1+1/v)*log(1+u)[0]-(1+1/(a*u))*log(1+a*v)[1]
    dh = ah+(1+1/u)*log(1+v)[1]-(1+1/(a*v))*log(1+a*u)[0]
    assert 0 < dl < dh
    lower, upper = (1-(1+1/u)/a)/dh, (1-(1+1/v)/a)/dl
    assert F(5827712, 10**7) < lower < upper < F(5827713, 10**7)
    print("The coefficient of the range lies between 0.5827712 and 0.5827713")

    # Stronger charge using the piecewise affine interpolant of log_2(1+d).
    # At a noninteger argument the interpolant is at most x minus the losses
    # at the first two hinges. Testing a subinterval lower bounds each loss.
    a = 110
    c = F(6222215, 10**7)
    def integral(t):
        # J(t) = integral_0^t log(a(1+bs)/(1+abs)) ds, decreasing in b.
        def bound(b, upper):
            y, z = 1+b*t, 1+a*b*t
            return (t*log(F(a))[upper]
                    +(y*log(y)[upper]-z*log(z)[not upper]/a)/b)
        return bound(v, False), bound(u, True)

    upper = c*integral(F(1))[1]
    for j, t in [(1, F(40917, 100000)), (2, F(5538, 100000))]:
        loss = log_bounds(F((j+1)**2, j*(j+2)))[0]/hi2
        term = c*integral(t)[0]-j*t
        assert loss > 0 and term > 0
        upper -= loss*term
    margin = 1-(1+1/u)/a-upper
    assert F(5, 10**8) < margin < F(6, 10**8)
    print("The interpolated charge proves a range coefficient above 0.6222215")


def direct(h, length, first):
    count = 1 << h
    g = first
    stop = first+count+length-1
    size = (3**h * (stop+100))//2**h
    w, s = word_and_integral(2*size+128)
    # D takes values at cuts. Supply all needed cuts including the right one.
    d = [2*y-3*x for x, y in enumerate(s)]
    assert len(d) > stop
    names = [bytes(w[t:t+length]) for t in range(g, g+count)]
    starts = list(range(g, g+count))
    ends = [x+length for x in starts]
    offsets = [[] for _ in starts]
    loss = [0]*count
    size_factors = [1]*count
    for i in range(h):
        assert stop < len(d)
        minimum = min(d[g:stop+1])
        width = max(d[g:stop+1])-minimum
        visits = [0]*(stop+1-g)
        branches = {}
        for j, (x, y) in enumerate(zip(starts, ends)):
            assert g <= x < y <= stop
            small = d[x:y+1]
            low = min(small)
            charge = width-(max(small)-low)
            z = low-minimum
            assert 0 <= z <= charge
            label = names[j], tuple(offsets[j])
            sample = bytes(w[x:y]), charge
            assert branches.setdefault(label, sample) == sample
            loss[j] += charge
            size_factors[j] *= 1+charge
            offsets[j].append(z)
            decoded = minimum+z-min(t-d[x] for t in small)
            # Rebuild the emission from its word and the parity of the recovered height.
            assert decoded == d[x]
            emitted = b"".join(bytes([2-((decoded+t) % 2)])*digit
                               for t, digit in enumerate(w[x:y]))
            assert emitted == w[s[x]:s[y]]
            visits[x-g] += 1
            visits[y-g] -= 1
        m = 0
        for n in visits:
            m += n
            assert 0 <= m <= length
        assert m == 0
        starts, ends = [s[x] for x in starts], [s[x] for x in ends]
        g, stop = s[g], s[stop]
    distinct = len(set(names))
    assert len(set(zip(names, map(tuple, offsets)))) == count
    assert all(f <= 1 << e for f, e in zip(size_factors, loss))
    # Product of conditional branch counts gives a valid leaf probability bound.
    assert sum(F(1, f) for f in size_factors) <= distinct
    # Jensen on the record tree without taking logarithms.
    from math import prod
    assert prod(size_factors)*distinct**count >= count**count
    assert (distinct**count << sum(loss)) >= 1 << (h*count)
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    options = parser.parse_args()
    constants()
    cases = [(2, 1, 0), (4, 7, 1), (7, 4, 47), (8, 1, 123), (9, 16, 0)]
    if options.extended:
        cases += [(10, 7, 39), (11, 3, 303), (12, 2, 25), (12, 1, 0)]
    n = sum(direct(*case) for case in cases)
    print(f"Verified {n} starts over {len(cases)} groups, including all overlaps")
