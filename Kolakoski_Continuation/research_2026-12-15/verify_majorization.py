#!/usr/bin/env python3
"""Independent optimization, counting and rational checks for the component trees."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

TYPES = 'PUVD'
UP = F(24577, 49152)
GAMMA = F(1500015600271525, 10**15)*F(2, 3)
Q = F(3, 2)


def endpoint_levels(p, n):
    # Direct recursion for the comparison vectors. Keep common denominators.
    a, d = p.numerator, p.denominator
    b = d-a
    x = {c: (1,) for c in TYPES}
    yield x
    for _ in range(n):
        x = dict(P=tuple(a*v for v in x['V'])+tuple(b*v for v in x['U']),
                 U=tuple(d*v for v in x['D']),
                 V=tuple(d*v for v in x['P']),
                 D=tuple(k*v for k in (a, b) for v in x['P']))
        yield x


def optimize(p, n):
    # Compute the largest attainable mass for every possible list size.
    # Max-plus convolution permits different descendant trees at each branch.
    a, d = p.numerator, p.denominator
    b = d-a
    opt = {t: [0, 1] for t in TYPES}
    checks = 0
    for h, ref in enumerate(endpoint_levels(p, n)):
        if h:
            new = {'U': [d*v for v in opt['D']], 'V': [d*v for v in opt['P']]}
            for t, rules in [('P', ['UV']), ('D', ['DD', 'PP'])]:
                best = [0]*(2**h+1)
                for l, r in rules:
                    for i, x in enumerate(opt[l]):
                        for j, y in enumerate(opt[r]):
                            best[i+j] = max(best[i+j], a*x+b*y, a*y+b*x)
                new[t] = best[:best.index(d**h)+1]
            opt = new
        for t in TYPES:
            z = [0]
            for v in sorted(ref[t], reverse=True):
                z.append(z[-1]+v)
            assert z[-1] == d**h and z == opt[t], (h, t)
            checks += len(z)
            for i, v in enumerate(z):
                assert v <= opt['V'][min(i, len(opt['V'])-1)]
    return checks


def trace(t, coins, h):
    i = free = 0
    for _ in range(h):
        if t in 'PD':
            t = 'P' if t == 'D' else 'VU'[coins[i]]
            i += 1
        else:
            free += 1
            t = 'D' if t == 'U' else 'P'
    return i, free


def refinement(h):
    stats = Counter()
    for stream in product([0, 1], repeat=h):
        cp, k = trace('P', stream, h)
        cd, j = trace('D', stream, h)
        assert cp <= cd and j <= k
        stats[k] += 1
    for k in range(1, h+2):
        expect = sum(comb(k-1, j) for j in range(k) if 2*k+j <= h)
        assert sum(n for f, n in stats.items() if f >= k) == expect*2**(h-k+1)
    paths = next(x for i, x in enumerate(endpoint_levels(F(1, 2), h)) if i == h)
    histogram = Counter(paths['P'])
    assert {k: v for k, v in stats.items()} == {q.bit_length()-1: q*v for q, v in histogram.items()}
    return 2**h


def above(a, t, z):
    return z**3 > a**t*z+(1-a)**t*(a**t+(1-a)**t)


def scaled_power_sum(a, r, s, digits=10):
    # Decide whether a*(a*r^2)^s + (1-a)*(a^2*r^3)^s exceeds 1.
    def up(x):
        y = x**s.numerator
        L, H = 0, 1
        scale = 10**digits
        while F(H, scale)**s.denominator < y:
            H *= 2
        while L+1 < H:
            m = (L+H)//2
            if F(m, scale)**s.denominator >= y:
                H = m
            else:
                L = m
        return F(H, scale)
    score = a*up(a*r**2)+(1-a)*up(a**2*r**3)
    assert score < 1 or score-F(1, 10**digits) > 1
    return score < 1


def constants():
    fair = F(1, 2)
    assert F(3, 2)*(2*UP-1) == F(1, 16384)
    assert F('1.5213797068')**3 < F('1.5213797068')+2
    assert F('1.5213797069')**3 > F('1.5213797069')+2
    for t, z, zq, zrep in [(2, '0.662363', '0.662373', '0.662377'),
                            (3, '0.442330', '0.442337', '0.442346')]:
        assert above(UP, t, F(z))
        assert above(fair, t, F(zq)/GAMMA**t)
        assert 2**(t-1)*F('3.09')**t < (20 if t == 2 else 120)
        assert max(F(z), F(zq)) < (1/Q)**(t-1)
        c = UP**(t-1)
        assert F(zrep)**3 > UP*c*F(zrep)+(1-UP)*c*c
    assert F('2.058023')*GAMMA*Q < F('3.09')
    assert above(fair, 3, (1/Q)**2)
    assert (1/Q)**9 < F(1, 16)/Q**3 + F(1, 128)
    assert F('0.662373')*Q < F('0.9968')**2
    assert F('0.662373')*Q*F('1.0047') < F('0.9992')**2
    for n, v in [(2000, '1.0047'), (6000, '1.001734')]:
        assert (F(v)/(1+F(1, n)))**n > 2*n
    assert (F('1.00185')/F('1.001734'))**6000 > 2
    assert (F('1.0051')/F('1.0047'))**2000 > 2
    assert F('1.0051')*F('0.662377')*Q < 1
    assert F('0.662377')*F('1.5097') < 1
    assert F('0.442346')*F('1.5035')**2 < 1
    assert F('0.442346')*(Q*F('1.00185'))**2 < 1
    assert F('0.662377')*(Q*F('1.00185')) < 1
    assert UP < F('0.71')**2
    assert scaled_power_sum(UP, Q, F(64, 25))
    assert scaled_power_sum(UP, F('1.5156'), F(1, 100))
    assert not scaled_power_sum(fair, Q, F(129, 50))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--extended', action='store_true')
    args = ap.parse_args()
    constants()
    bound = 13 if args.extended else 9
    total = sum(optimize(p, bound) for p in [F(1, 2), UP, F(2, 3), F(9, 10)])
    streams = sum(refinement(h) for h in range(1, 18 if args.extended else 12))
    print(f'{total} optimal partial sums through height {bound}, {streams} coin streams, rational bounds passed.')


if __name__ == '__main__':
    main()
