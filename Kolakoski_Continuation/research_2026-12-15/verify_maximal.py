#!/usr/bin/env python3
"""Independent checks of maximal matches and their two integer weights."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil
from pathlib import Path

from verify_complexity import DATA, compare
from verify_raw import height, literal_word
from verify import size

UNIT = 10**12


def fixed(m):
    """Alternating expansion of blocks of 8 driver symbols. Starts with 2."""
    table = {bytes(x): b"".join(bytes([2-i%2])*v for i, v in enumerate(x))
             for x in product((1, 2), repeat=8)}
    w = bytearray(literal_word(16))
    del w[sum(w[:8]):]
    i = 8
    while len(w) < m:
        if i+8 <= len(w):
            w.extend(table[bytes(w[i:i+8])])
            i += 8
        else:
            w.extend(b"\2"*w[i]+b"\1"*w[i+1])
            i += 2
    del w[m:]
    return w


def split(w):
    """Extend equal words recursively. Subtract all right and left extensions."""
    m = len(w)
    count = Counter()
    todo = [(0, list(range(m)))]
    while todo:
        length, starts = todo.pop()
        nxt = [[], [], []]
        left = [0, 0, 0]
        both = Counter()
        for a in starts:
            before = w[a-1] if a else 0
            after = w[a+length] if a+length<m else 0
            nxt[after].append(a)
            left[before] += 1
            if before and after:
                both[before, after] += 1
        if length:
            f = lambda k: k*(k-1)
            x = f(len(starts))-sum(map(f, left[1:]))+sum(map(f, both.values()))
            x -= sum(f(len(a)) for a in nxt[1:])
            assert x >= 0 and x % 2 == 0
            if x:
                key = length, height(w[starts[0]:starts[0]+length])
                count[key] += x
        todo.extend((length+1, a) for a in nxt[1:] if len(a) > 1)
    return count


def lag_scan(w):
    out = Counter()
    for lag in range(1, len(w)):
        i = 0
        while i+lag < len(w):
            j = i
            while i+lag < len(w) and w[i] == w[i+lag]:
                i += 1
            if i > j:
                out[i-j, height(w[j:i])] += 2
            i += 1
    return out


def weights(n, length, h):
    """First contribution multiplied by 2^n, second unscaled."""
    j = min(h, n)
    extra = ((length << j)//(3**j)).bit_length()
    return 9**j << (n-j+h-j), length*3**j*max(1, extra)


def check(path, direct, brute, write):
    data = defaultdict(Counter)
    with path.open() as stream:
        for r in csv.DictReader(stream):
            n, l, h, p = map(int, r.values())
            assert (l, h) not in data[n]
            assert p > 0 and p % 2 == 0 and 0 < l < size(n)
            assert (h == 0) == (l == 1) and 0 <= h < l
            data[n][l, h] = p
    assert list(data) == list(range(1, max(data)+1))
    assert max(data) >= direct >= brute
    out = []
    prefix = {}
    with (DATA/"prefix.csv").open() as stream:
        for row in csv.DictReader(stream):
            prefix[int(row["N"])] = int(row["end_sum"])
    word = fixed(size(max(data)))
    for n, c in data.items():
        m = size(n)
        if n <= direct:
            w = literal_word(m)
            assert w == word[:m]
            assert c == split(w)
            if n <= brute:
                assert c == lag_scan(w)
        one = word.count(b"\1", 0, m)
        assert m-2*one == prefix[n]
        eq = one*(one-1)+(m-one)*(m-one-1)
        # Two-letter strings with distinct ends cannot self-overlap at
        # shift 1. Doubles cannot overlap either, by absence of triples.
        cnt = [word.count(bytes(pair), 0, m) for pair in product((1, 2), repeat=2)]
        assert sum(cnt) == m-1
        assert sum(c.values()) == eq - sum(x*(x-1) for x in cnt)
        assert sum(l*p for (l, h), p in c.items()) == eq
        a = g = 0
        for (l, h), v in c.items():
            x, y = weights(n, l, h)
            a += x*v
            g += y*v
        score = F(a, (m*m)<<n)+F(g, m*m)
        out.append((n, m, sum(c.values()), eq, max(l for l, h in c),
                    max(h for l, h in c), a, g, ceil(score*UNIT), ceil(score*UNIT/n)))
    print(f"Maximal matches through {max(data)}, recursive through {direct}, lag scan through {brute}")
    print(out[-1])
    if path.resolve() == (DATA/"maximal.csv").resolve():
        header = ("N,sites,pairs,covered,longest,greatest_height,A_times_2powN,G,"
                  "score_up_x1e12,score_per_N_up_x1e12")
        compare(DATA/"maximal_summary.csv", header, out, write)
    else:
        assert not write


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=DATA/"maximal.csv")
    cli.add_argument("--direct", type=int, default=7)
    cli.add_argument("--brute", type=int, default=5)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    check(opt.raw, opt.direct, opt.brute, opt.write)
