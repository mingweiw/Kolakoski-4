#!/usr/bin/env python3
"""Check the exact circles, two counting graphs, positive walks and tail bound."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
import gzip
from itertools import product, groupby
from math import factorial
from pathlib import Path

from canonical_cycle import DATA, actions, circle, depth_for, thresholds
from circle_graph import count, masks, regimes
from count_circles import data, phase_tours, word_counts


def compressed(sample, h):
    # Differentiate at the actual changes. Carry the colors of the first
    # run rather than trusting a generator's orientation conventions.
    a = bytearray(sample)
    assert len(a) == 2*3**h and set(a) == {1, 2}
    state = [0]*len(a)
    assert Counter(a) == {1: 3**h, 2: 3**h}
    for j in range(1, h+1):
        assert a[0] != a[-1]
        starts = [i for i, x in enumerate(a) if x != a[i-1]]
        state = [2*state[i]+a[i]-1 for i in starts]
        a = bytearray(v-u for u, v in zip(starts, starts[1:]+[len(a)]))
        assert len(a) == (2 << j)*3**(h-j)
        assert set(a) == {1, 2}
        c = Counter(zip(a, state))
        assert len(c) == 2 << j and set(c.values()) == {3**(h-j)}


def height(v):
    h = 0
    while len(v) > 1:
        runs = [sum(1 for _ in g) for _, g in groupby(v)]
        assert max(runs) <= 2
        lo = int(runs[0] == 1)
        hi = len(runs)-int(runs[-1] == 1)
        v = runs[lo:hi]
        h += 1
    return h, len(v)


def windows(sample, n):
    w = sample+sample[:n]
    return Counter(w[i:i+n] for i in range(len(sample)))


def check_digits(stop):
    distinct = 0
    for h, end in thresholds():
        if h > stop:
            break
        assert depth_for(end) == (h, end) and depth_for(end+1)[0] == h+1
        w = bytes(circle(h))
        s = bytes(circle(h, True))
        for word in [w, s]:
            compressed(word, h)
        a = windows(w, end)
        assert a == windows(s, end)
        for word, m in a.items():
            j, e = height(word)
            assert m*(3**j)*(2**e) == len(w)
        # The observed smooth cylinders already exhaust all probability.
        distinct += len(a)
    sample = gzip.decompress((DATA/"circle300.txt.gz").read_bytes())
    assert sample.endswith(b"\n") and sample.count(b"\n") == 1
    raw = bytes(i-48 for i in sample[:-1])
    assert raw == bytes(circle(11))
    compressed(raw, 11)
    print(f"{distinct} longest-window counts. Full 354,294-site sample parsed through 11 levels.")


def turns(h):
    # Exhaust every ordering of the two outgoing digit moves.
    x, z = actions(h)
    n = 1 << h
    result = 0
    for order in range(0, 1 << n, 2):   # first arrow fixed at phase 0
        u = 0
        visited = bytearray(n)
        length = 0
        while visited[u] < 2:
            j = visited[u] ^ ((order >> u) & 1)
            visited[u] += 1
            u = (x, z)[j][u]
            length += 1
        result += length == 2*n
    return result


def small_binary_counts():
    # Every length-18 candidate needs nine copies of each letter and
    # exactly one canonical rotation. Directly test its window lists.
    from itertools import combinations
    want = {n: windows(bytes(circle(2)), n) for n in (4, 5, 6)}
    counts = Counter()
    for ones in combinations(range(18), 9):
        a = bytearray([2])*18
        for j in ones:
            a[j] = 1
        s = bytes(a)
        if any(s > s[i:]+s[:i] for i in range(1, 18)):
            continue
        for n, table in want.items():
            counts[n] += windows(s, n) == table
    for n in want:
        assert count(2, n)[0] == counts[n]


def graphs(extended, path):
    stop = 8 if extended else 6
    with path.open() as f:
        rows = [tuple(map(int, r.values())) for r in csv.DictReader(f)]
    largest = max(r[0] for r in rows)
    assert list(data(stop)) == [r for r in rows if r[0] <= stop]
    expected = []
    i = 1
    for h, end in thresholds():
        if h > largest:
            break
        for n in sorted({i, end}):
            expected.append((h, n))
        i = end+1
    assert [(r[0], r[1]) for r in rows] == expected
    for h, n, length, words, branches, tours, cc in rows:
        assert length == 2*3**h and 0 < branches <= words <= length
        assert 0 < tours <= cc and tours <= 2**((1 << h)-1)
        if h and n == dict(thresholds())[h]:
            f = sum(m > n for m in masks(h))
            assert cc <= tours*(1 << f)
    comparisons = 0
    for h, a, b in regimes():
        if h > stop:
            break
        words = bytes(circle(h, True))
        t = phase_tours(h)
        if h <= (4 if extended else 3):
            assert turns(h) == t
        previous = None
        for n in range(a, b+1):
            c, f = count(h, n)
            assert t <= c <= t*(1 << f)
            assert previous is None or previous >= c
            previous = c
            assert word_counts(words, n)[2] == c
            comparisons += 1
    if extended:
        small_binary_counts()
    print(f"{comparisons} comparisons between protected and ordinary word graphs.")


def step_colors(a, h, x):
    # Expand all letters literally at each level, with the current first
    # color read from the indicated bit. Return the next phase.
    w = [a]
    out = x
    for j in range(h):
        out ^= (len(w)&1) << j
        b = (x >> j)&1
        w = [1+(b ^ (i&1)) for i, length in enumerate(w) for _ in range(length)]
    return out


def primitive_walk(h, length):
    m = 1 << (h-1)
    table = [[step_colors(d, h, x) for x in range(2*m)] for d in (1, 2)]
    four = [[b[a[2*i]]//2 for a in table for b in table] for i in range(m)]
    totals = [0]*length
    collisions = 0
    for start in range(m):
        v = [0]*m
        v[start] = 1
        for j in range(1, length+1):
            w = [0]*m
            for (a, b, c, d), k in zip(four, v):
                if k:
                    w[a] += k
                    w[b] += k
                    w[c] += k
                    w[d] += k
            v = w
            totals[j-1] += v[start]
            if 2*j == length:
                collisions += sum(k*k for k in v)
    return totals, collisions


def walk_checks(extended):
    tests = {}
    with (DATA/"positive_traces.csv").open() as f:
        for key, series in groupby(csv.DictReader(f), lambda r: int(r["height"])):
            rows = list(series)
            assert key not in tests
            returns = []
            p = []
            for i, row in enumerate(rows, 1):
                paths = 1 << (key-1+2*i)
                assert int(row["pairs"]) == i and int(row["paths"]) == paths
                assert 0 <= int(row["returns"]) <= paths
                assert bool(row["collisions"]) == (i == len(rows))
                returns.append(int(row["returns"]))
                p.append(F(returns[-1], paths))
            b = int(rows[-1]["collisions"])
            assert len(rows)%2 == 0 and b >= returns[-1]
            if key == 10 and extended:
                assert primitive_walk(key, len(rows)) == (returns, b)
            tests[key] = p, F(b, paths)
    heights = sorted(tests)
    for x, y in zip(heights, heights[1:]):
        assert all(i >= j for i, j in zip(tests[x][0], tests[y][0]))
    p, u = tests[18]
    assert len(p) == 16 and u == F(12942673136, 562949953421312)
    p, u = tests[20]
    assert len(p)==20 and u==F(1651723000688,576460752303423488)
    s = sum(a/i for i, a in enumerate(p, 1))
    m,r = 1 << 19,F(709,1000)
    assert s<F(2818,10**9) and 0<m*u-1<r*r
    one = F(1,m)
    # After k=299, each block of ten terms has denominator >= 320.
    tail = sum(r**(k//10)/(20+k) for k in range(1,300))+r**30*10/(320*(1-r))
    residual = (u-one)*tail
    assert residual<F(823,10**9)
    log2_lo = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(9))
    assert log2_lo > F(69314718, 10**8)
    t, log_bound = 13_420_000, F(13417,1000)
    assert sum(log_bound**j/factorial(j) for j in range(80)) > F(t, len(p))
    cost = (s+one*log_bound+residual+F(13104, t)**2)/2
    assert cost < F(151, 10**7) and log2_lo-cost > F(693132, 10**6)
    assert cost < F(22, 10**6)*log2_lo
    print(f"Return counts through {heights[-1]} bits. Entropy loss below {float(cost):.10f} nats.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    p.add_argument("--table", type=Path, default=DATA/"circles.csv")
    a = p.parse_args()
    check_digits(8 if a.extended else 6)
    graphs(a.extended, a.table)
    walk_checks(a.extended)


if __name__ == "__main__":
    main()
