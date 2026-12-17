#!/usr/bin/env python3
"""Periodic path census, literal decoding and finite renewal identities."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from verify_trit_pressure import forward
from verify_returns import expand

DATA = Path(__file__).resolve().parent/"data"
HEADER = "period,depth,total,checked,groups,left,pairs,width,key,left_id,right_id,hash"
MASK = 2**64-1
MOD = 1000000007


def decode_id(m):
    path = []
    while m >= 3:
        path.append(m % 3)
        m //= 3
    assert m == 1 and path
    return tuple(reversed(path))


def primitive(t):
    return all(t[j:]+t[:j] != t for j in range(1, len(t)))


def words(h):
    for n in range(1, h+1):
        for i, t in enumerate(product(range(3), repeat=n)):
            if primitive(t):
                label = 3**n+i
                assert decode_id(label) == t
                yield label, t


def key(t, h):
    # Integrate one digit at a time. The next trit specifies the
    # required color at the marked site after this integration.
    u = (t*(1+h//len(t)))[:h]
    v, length, p = forward(u)
    assert 0 <= p < length
    return sum((c-1) << i for i, c in enumerate(v))


def small(period, rows):
    current = dict(words(period))
    comparisons = 0
    for row in rows:
        _, d, total, tested, *_ = row
        values = sorted((key(t, d), k) for k, t in current.items())
        assert len(values) == tested
        comparisons += tested
        old = current
        current = {}
        width = 1
        groups = pairs = x = k = a = b = 0
        for v, m in values:
            x = ((x*MOD+v)*MOD+m) & MASK
        i = 0
        while i < tested:
            j = i+1
            while j < tested and values[i][0] == values[j][0]:
                j += 1
            n = j-i
            if n > 1:
                groups += 1
                pairs += n*(n-1)//2
                if n > width:
                    width = n
                    k, a = values[i]
                    b = values[i+1][1]
                for _, m in values[i:j]:
                    current[m] = old[m]
            i = j
        assert row == (period, d, total, tested, groups, len(current), pairs, width, k, a, b, x)
    assert not current
    return comparisons


def check(lines, extended):
    groups = {}
    for row in lines:
        assert len(row) == len(HEADER.split(","))
        groups.setdefault(row[0], []).append(row)
    assert groups and max(groups) <= 18
    # Count primitive words using least period as the partition.
    numbers = {}
    for n in range(1, max(groups)+1):
        numbers[n] = 3**n-sum(v for d, v in numbers.items() if not n % d)
    comparisons = 0
    for n, rows in groups.items():
        count = sum(numbers[t] for t in range(1, n+1))
        remaining = count
        last_h, last_width, last_count = 0, count, count*(count-1)//2
        for _, h, total, tested, shared, left, pairs, width, v, x, y, code in rows:
            assert last_h < h <= 63 and count == total and 0 < tested == remaining
            assert 1 <= width <= last_width and 0 <= pairs <= last_count
            assert 0 <= code <= MASK
            assert 0 <= 2*shared <= left <= shared*width and left <= tested
            assert count-left+shared <= (1 << h)
            if left:
                assert 0 <= v < (1 << h) and 0 < x < y
                assert width >= 2 and 2*pairs <= left*(width-1)
                assert 2*pairs >= width*(width-1)+left-width
                assert (2*pairs+left)*shared >= left*left
                for m in (x, y):
                    t = decode_id(m)
                    assert len(t) <= n and primitive(t)
                    if h <= (23 if extended else 15):
                        assert key(t, h) == v
            else:
                assert width == 1 and not (pairs or x or y or v)
            remaining = left
            last_h, last_width, last_count = h, width, pairs
        assert remaining == 0
        if n <= (8 if extended else 5):
            comparisons += small(n, rows)
    print(f"{len(groups)} complete searches. {comparisons:,} literal periodic prefixes.")
    return groups


def law_test(n):
    # All finite rows from every binary prefix. Compare the digit
    # expansion with the trit description for every marked offset.
    freq = {}
    for t in product(range(3), repeat=n):
        v, L, p = forward(t)
        own, _ = expand((v[0],), v[1:])
        assert sum(own) == L
        used = freq.setdefault(v, set())
        assert p not in used
        used.add(p)
    assert len(freq) == 2**n and sum(map(len, freq.values())) == 3**n
    for v, positions in freq.items():
        assert positions == set(range(len(positions)))
    print(f"{3**n:,} trit paths give every offset exactly once at depth {n}.")


def load(path):
    with path.open() as f:
        assert next(f).strip() == HEADER
        return [tuple(map(int, row.split(","))) for row in f]


def renewal(table, d, target, c, last):
    # Abstract finite substitutions. The spectral radius of the class
    # through letter 0 is 2. A path to letter 2 never comes back.
    m = len(table)

    def push(v):
        return [sum(v[a]*table[a].count(b) for a in range(m)) for b in range(m)]

    starts = []
    for a in range(m):
        path = [int(b == a) for b in range(m)]
        items = [path]
        for _ in range(last):
            path = push(path)
            items.append(path)
        starts.append(items)
    all_paths = starts[0]
    a = [v[0] for v in all_paths]
    f = [0]
    u = [all_paths[0]]
    for n in range(1, last+1):
        v = push(u[-1])
        f.append(v[0])
        v[0] = 0
        u.append(v)
        assert a[n] == sum(f[j]*a[n-j] for j in range(1, n+1))
        assert all_paths[n] == [sum(a[j]*u[n-j][z] for j in range(n+1)) for z in range(m)]
        assert not (n % d) or not a[n]
        assert not (n > 2) or v == [0, 0, 1]
    assert sum(F(x, 2**j) for j, x in enumerate(f)) == 1
    mean = sum(F(j*x, 2**j) for j, x in enumerate(f))
    assert c[0]*mean == d
    for i in range(d):
        v = [sum(F(u[n][b], 2**n) for n in range(i, last+1, d)) for b in range(m)]
        # The geometric tail consists of the one path ending at 2.
        first = last+1+(i-last-1) % d
        v[2] += F(1, 2**first)/(1-F(1, 2**d))
        assert v == target[i]
        assert push(v) == [2*x for x in target[(i+1) % d]]
        assert sum(x*y for x, y in zip(c, v)) == 1
        for b, w in enumerate(v):
            if w:
                approx = starts[b][last]
                expected = target[(i+last) % d]
                assert sum(abs(F(x, 2**last)-c[b]*y)
                           for x, y in zip(approx, expected)) <= F(last*4, 2**last)
    for j in range(m):
        assert sum(c[x] for x in table[j]) == 2*c[j]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    p.add_argument("--merge", type=Path, nargs="+")
    p.add_argument("--path", type=Path, default=DATA/"periodic_paths.csv")
    p.add_argument("--write", action="store_true")
    opt = p.parse_args()
    x = 90 if opt.extended else 25
    renewal(((0, 1, 2), (0, 0), (2,)), 1,
            ([1, F(1, 2), 1],), [F(2, 3), F(2, 3), 0], x)
    renewal(((1, 1, 2), (0, 0), (2,)), 2,
            ([1, 0, F(1, 3)], [0, 1, F(2, 3)]), [1, 1, 0], x)
    print(f"First and last return identities through {x} steps on two test substitutions.")
    law_test(8 if opt.extended else 6)
    lines = [row for path in opt.merge for row in load(path)] if opt.merge else load(opt.path)
    groups = check(lines, opt.extended)
    if opt.write:
        assert opt.merge
        with opt.path.open("w") as f:
            print(HEADER, file=f)
            for n in sorted(groups):
                for row in groups[n]:
                    print(*row, sep=",", file=f)


if __name__ == "__main__":
    main()
