#!/usr/bin/env python3
"""Exact finite replays for the two iterated-cut records, ranges and constants."""
import argparse
import csv
from fractions import Fraction as F
from itertools import accumulate, product
from math import ceil, floor, prod
from pathlib import Path

from verify_complexity import log_bounds
from verify_observations import word_and_integral


def constants():
    # I is increasing in w. Here w = ln(2)/ln(3/2) at all heights.
    w = log_bounds(F(2))[1]/log_bounds(F(3, 2))[0]
    w = F(ceil(10**12*w), 10**12)
    upper = (1+w)*log_bounds(1+w)[1]-w*log_bounds(w)[0]
    assert upper < F(18, 10)
    bounds = []
    for t in range(2, 13):
        j = sum(F(13, 11)**i for i in range(t))
        bounds.append(floor(10**7*(t-t//2)/((2**t+5*j)*upper)))
    print("At (3/2)^t, lower bounds on the range constant times 10^7 at t=2..12", bounds)
    data = Path(__file__).resolve().parent/"data"
    with (data/"growth.csv").open() as f:
        row = next(r for r in csv.DictReader(f) if int(r["h"]) == 33)
    lo, hi = [F(int(row[key+"_x1e15"]), 10**15) for key in ("lower", "upper")]
    options = []
    for t in range(1, 12):
        for k in range(1+t//2):
            for a in range(ceil(lo**t*2**k), floor(hi**t*2**k)+1):
                if k == 0 or a % 2:
                    options.append((t, a, 2**k))
    assert options == [(11, 173, 2)], options
    print("Rational bounded-error candidates through height 11", options)


def transition_checks(depth):
    cases = 0
    for t in range(1, depth+1):
        for bits in product([0, 1], repeat=t+1):
            if bits[-1] >= bits[0]:
                assert sum(x > y for x, y in zip(bits, bits[1:])) <= t//2
                cases += 1
    return cases


def compose(s, t, n):
    for _ in range(t):
        n = s[n]
    return n


def span(a, i, j):
    values = a[i:j+1]
    return min(values), max(values)-min(values)


def direct(t, a, b, h, l, g):
    assert F(a, b) > 1 and F(a, b).denominator == b > 1
    H, B = h*t, b**h
    stop = g+B+l-1
    size = 2*(stop+80)
    while True:
        w, s = word_and_integral(size)
        try:
            N = compose(s, H, stop)
            compose(s, t+1, N)
            break
        except IndexError:
            size *= 2
    d = [2*p-3*i for i, p in enumerate(s)]
    e = [b*compose(s, t, n)-a*n for n in range(N+1)]
    c = max(e)-min(e)  # b C
    T = 2**(t+1)+ceil(5*c*max(F(1, b), F(1, a-b)))
    for n in range(stop+1):
        assert 2*e[s[n]]-3*e[n] == b*d[compose(s, t, n)]-a*d[n]
    for n in range(N+1):
        k = n+1
        for _ in range(t):
            k = 1+s[k-1]
        assert e[n] == b*(k-1)-a*n
    outer = []
    for i in range(H+1):
        outer.append((span(d, g, stop), span(e, g, stop)))
        if i == 0:
            first = g
        g, stop = s[g], s[stop]
    records, odd_records = {}, {}
    for n in range(first, first+B):
        y = [n]
        end = [n+l]
        for _ in range(H):
            y.append(s[y[-1]])
            end.append(s[end[-1]])
        words = [bytes(w[p:u]) for p, u in zip(y, end)]
        dw = [span(d, p, u) for p, u in zip(y, end)]
        large = [width > T for _, width in dw]
        for i in range(H):
            color = y[i] % 2
            assert words[i+1] == b"".join(bytes([2-((j+color) % 2)])*digit
                                            for j, digit in enumerate(words[i]))
        for i in range(0, H, t):
            assert large[i] <= large[i+t]
            assert sum(large[j] > large[j+1] for j in range(i, i+t)) <= t//2
        # Transport every internal cut from its word alone. Check the two
        # prefix potentials including their right endpoints.
        z, costs = [], []
        for i in range(H-t+1):
            cuts = list(range(len(words[i])+1))
            for j in range(i, i+t):
                partial = list(accumulate(words[j], initial=0))
                cuts = [partial[x] for x in cuts]
            relative = [b*x-a*j for j, x in enumerate(cuts)]
            assert relative == [e[x]-e[y[i]] for x in range(y[i], end[i]+1)]
            base, total = outer[i][1]
            slack = total-(max(relative)-min(relative))
            offset = e[y[i]]+min(relative)-base
            assert 0 <= offset <= slack
            costs.append(slack+1)
            z.append(offset)
            decoded = base+offset-min(relative)
            assert decoded == e[y[i]]
            if b % 2:
                assert (a*(y[i] % 2)+decoded) % 2 == y[i+t] % 2
            discrepancy_error = [b*(d[y[i+t]+x]-d[y[i+t]])-a*(d[y[i]+j]-d[y[i]])
                                 for j, x in enumerate(cuts)]
            assert max(discrepancy_error)-min(discrepancy_error) <= 5*c
            if large[i+t]:
                opposite = [-b*(d[y[i+t]+x]-d[y[i+t]])-a*(d[y[i]+j]-d[y[i]])
                            for j, x in enumerate(cuts)]
                assert max(opposite)-min(opposite) > 5*c
        bits = []
        charge = 0
        weight = 1
        for i in range(H):
            base, total = outer[i][0]
            low, width = dw[i]
            charge += min(total, T+1)-min(width, T+1)
            if i >= t-1 and large[i+1]:
                continue
            if i < t-1 or large[i] or total > T:
                bits.append(y[i] % 2)
                weight *= 2
            else:
                assert 0 <= low-base <= total-width
                prefix = list(accumulate((2*u-3 for u in words[i]), initial=0))
                assert (base+(low-base)-min(prefix)) % 2 == y[i] % 2
                bits.append(low-base)
                weight *= 1+total-width
        assert weight <= 2**(t-1+h*(t//2)+charge)
        key = words[0], tuple(bits), tuple(z[::t])
        assert key not in records
        records[key] = weight*prod(costs[::t])
        if b % 2:
            odd = words[0], tuple(x % 2 for x in y[:t]), tuple(z)
            assert odd not in odd_records
            odd_records[odd] = 2**t*prod(costs)
    for pool in (records, odd_records):
        if pool:
            assert len(pool) == B
            classes = len({key[0] for key in pool})
            # Outgoing probabilities on each finite decision tree sum to one.
            assert sum(F(1, x) for x in pool.values()) <= classes
    return B, len(odd_records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    ext = parser.parse_args().extended
    constants()
    cases = [(1, 3, 2, 6, 5, 0), (2, 9, 4, 3, 9, 8),
             (3, 27, 8, 2, 2, 27), (2, 7, 3, 4, 5, 13),
             (3, 17, 5, 2, 7, 91), (4, 31, 6, 2, 2, 52)]
    if ext:
        cases += [(4, 81, 16, 2, 23, 0), (5, 243, 32, 2, 2, 192),
                  (3, 27, 8, 3, 9, 301), (1, 10, 7, 4, 7, 31),
                  (2, 7, 3, 6, 3, 5), (3, 37, 11, 2, 25, 705)]
    count, odd = map(sum, zip(*(direct(*args) for args in cases)))
    print(f"Verified {count} starting positions, {odd} also by odd-denominator reconstruction")
    print("Admissible transition patterns checked", transition_checks(15 if ext else 9))
