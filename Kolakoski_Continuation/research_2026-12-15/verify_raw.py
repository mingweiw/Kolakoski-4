#!/usr/bin/env python3
"""Check raw ordered-pair counts and enclose the sum of square roots."""
import argparse
import csv
from collections import Counter, defaultdict
from itertools import groupby, product
from math import isqrt
from pathlib import Path

from verify_complexity import DATA, compare, extend, rows

UNIT = 10**12


def literal_word(n):
    w = b"\2"
    while len(w) < n:
        w = extend(w, 2)
    return w[:n]


def height(w):
    h = 0
    while len(w) > 1:
        r = [sum(1 for _ in g) for _, g in groupby(w)]
        assert max(r) <= 2
        w = bytes(r[int(r[0] == 1):len(r)-int(r[-1] == 1)])
        h += 1
    return h


def exhaustive(n, reverse):
    """Compare every pair of distinct raw starting positions."""
    m = 2*3**n
    cap = 3**n//2**n
    w = literal_word(m)
    if reverse:
        w = w[::-1]
    hit = Counter()
    for i in range(m):
        for j in range(i+1, m):
            l = 0
            while l < cap and j+l < m and w[i+l] == w[j+l]:
                l += 1
            hit[l, min(n, height(w[i:i+l]))] += 2
    return hit


def independently(n, reverse):
    """Count all words of each length. Subtract pairs extending at the right."""
    m = 2*3**n
    cap = 3**n//2**n
    w = literal_word(m)
    if reverse:
        w = w[::-1]
    pairs = {b"": m*(m-1)}
    hit = Counter()
    for l in range(1, cap+2):
        if l <= cap:
            words = Counter(w[i:i+l] for i in range(m-l+1))
            nxt = {u: k*(k-1) for u, k in words.items() if k > 1}
        else:
            nxt = {}
        for u, k in nxt.items():
            pairs[u[:-1]] -= k
        for u, k in pairs.items():
            assert k >= 0
            if k:
                hit[l-1, min(n, height(u))] += k
        pairs = nxt
    return hit


def local_facts():
    # Bounding the loss of an end when passing up a level. Four
    # consecutive run lengths covering the missing margin must span
    # more than 3 old sites plus the first exposed singleton.
    for r in product((1, 2), repeat=4):
        if r[0] == r[1] == r[2] or r[1] == r[2] == r[3]:
            continue
        assert sum(r)-(r[0]-1) >= 5
    words = [b"\2"]
    for _ in range(8):
        words = [extend(u, a) for u in words for a in (1, 2)]
    assert len(words) == 256 and min(map(len, words)) == 14
    # Chain check on a literal hierarchy. Each H-word touches at most
    # seven H-tiles. Verify both descendant selection and the alternative
    # one-sided tests at every central offset on short words.
    w = literal_word(1024)
    parent = [0]
    for a, b in zip(w, w[1:]):
        parent.append(parent[-1]+(a != b))
    for i in range(384):
        for l in range(1, 96):
            a, b = i, i+l-1
            for _ in range(height(w[i:i+l])):
                a, b = parent[a], parent[b]
            assert b-a+1 <= 7
    for j in range(8, 12):
        for u in words[::7]:
            v = u
            for _ in range(j-8):
                v = extend(v, 1)
            l = len(v)
            for x in range(l//4, l-l//4):
                assert max(height(v[:x+1]), height(v[x:])) > j-8


def check(path, direct, brute, write):
    records = defaultdict(Counter)
    prev = (-1, -1, -1, -1)
    with path.open() as stream:
        rd = csv.reader(stream)
        assert next(rd) == ["N", "reverse", "length", "capped_height", "pairs"]
        for r in rd:
            n, rev, l, h, count = map(int, r)
            assert rev in (0, 1) and count > 0 and count % 2 == 0 and prev < (n, rev, l, h)
            assert 0 <= l <= 3**n//2**n and 0 <= h <= n
            assert (h == 0) == (l <= 1)
            records[n, rev][l, h] = count
            prev = n, rev, l, h
    maxima = max(records)[0]
    assert sorted(records) == list(product(range(1, maxima+1), range(2)))
    assert 0 <= brute <= direct <= maxima
    signs = {int(r["N"]): int(r["end_sum"]) for r in rows(DATA/"prefix.csv")}
    full = {int(r["n"]): int(r["smooth"]) for r in rows(DATA/"complexity.csv")}
    out = []
    for (n, rev), data in sorted(records.items()):
        m = 2*3**n
        cap = 3**n//2**n
        assert sum(data.values()) == m*(m-1)
        assert data[0, 0]*2 == m*m-signs[n]**2
        bylength = [0]*(cap+1)
        low = high = 0
        for (l, h), count in data.items():
            bylength[l] += count
            rad = l*6**h*UNIT*UNIT
            root = isqrt(rad)
            low += root*count
            high += (root+(root*root < rad))*count
        equal = 0
        for l in range(cap, 0, -1):
            equal += bylength[l]
            if l in full:
                size = m-l+1
                assert (equal+size)*full[l] >= size**2
        if n <= direct:
            assert data == independently(n, rev), (n, rev)
        if n <= brute:
            assert data == exhaustive(n, rev), (n, rev)
        if not rev:
            forward = low, high, bylength
            continue
        assert bylength == forward[2]
        lo = (low+forward[0])//(2*m*m)
        hi = -(-(high+forward[1])//(2*m*m))
        assert 0 <= hi-lo <= 2
        out.append((n, m, cap, sum(data.values()), bylength[cap], lo, hi))
        print(f"N={n}, length cap {cap}, raw score in [{lo},{hi}] / {UNIT}")
    if path.resolve() == (DATA/"raw_pairs.csv").resolve():
        compare(DATA/"raw_summary.csv",
                "N,sites,cap,ordered_pairs,at_cap_per_direction,score_low_x1e12,score_high_x1e12",
                out, write)
    else:
        assert not write
    print(f"Independent word counts through {direct}, every off-diagonal comparison through {brute}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=DATA/"raw_pairs.csv")
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--direct", type=int, default=8)
    cli.add_argument("--brute", type=int, default=4)
    args = cli.parse_args()
    local_facts()
    check(args.raw, args.direct, args.brute, args.write)
