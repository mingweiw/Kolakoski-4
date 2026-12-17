#!/usr/bin/env python3
"""Finite checks of the two counting arguments using variable tile heights."""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import groupby, product

from verify_complexity import extend
from verify_levels import realize
from verify_observations import word_and_integral


def lengths(raw):
    counts = [len(raw)]
    while len(raw) > 1:
        spans = [sum(1 for _ in group) for _, group in groupby(raw)]
        assert max(spans) <= 2
        raw = bytes(spans[int(spans[0] == 1):len(spans)-int(spans[-1] == 1)])
        counts.append(len(raw))
    return counts


def cuts_and_words(limit, sizes):
    raw, s = word_and_integral(limit)
    raw = bytes(raw)
    total = pairs = maxchoices = 0
    examples = [b"\2"]
    for _ in range(7):
        examples = [extend(v, i) for v in examples for i in (1, 2)]
    assert min(map(len, examples)) == 10
    maxpre = max(map(len, examples))
    for n in sizes:
        found = defaultdict(set)
        cuts = list(range(min(len(s), 4097)))
        keys = [bytes([a]) for a in raw[:len(cuts)-1]]
        for h in range(1, 17):
            old = cuts
            cuts = [s[x] for x in old if x < len(s)]
            if len(cuts) < 2:
                break
            keys = [keys[i]+bytes([2-old[i]%2]) for i in range(len(cuts)-1)]
            large = [x for x, y in zip(cuts, cuts[1:]) if 4*(y-x) >= n]
            incoming = [bisect_right(large, x+n)-bisect_left(large, x-n) for x in cuts]
            outgoing = [bisect_right(cuts, x+n)-bisect_left(cuts, x-n) for x in large]
            assert max(incoming) <= 9 and sum(incoming) == sum(outgoing)
            pairs += sum(outgoing)
            for i, key in enumerate(keys):
                if key[0] != 2 or 4*(old[i+1]-old[i]) >= n:
                    continue
                a, b = cuts[i:i+2]
                if 4*(b-a) < n or a < n or i+1 == len(keys):
                    continue
                tile = key[:1]
                for color in key[1:]:
                    tile = extend(tile, color)
                assert tile == raw[a:b] and 2*(b-a) < n
                for r in sorted({0, n//9, n//4, n//2-1}):
                    w = raw[a-r:a-r+n]
                    if len(w) != n or a-r+n > cuts[-1]:
                        continue
                    ds = lengths(w)
                    H = len(ds)-1
                    assert H >= h-7
                    if H > h:
                        j = bisect_left(cuts, a-r)
                        k = bisect_right(cuts, a-r+n)-1
                        assert k-j >= ds[h]
                        assert ds[h]*3**(H-h) * 4**4 >= 4**(H-h) * 3**4
                    found[w, h].add((key, r))
                    total += 1
        mx = max(map(len, found.values()))
        assert mx <= 2**7*(6+4*maxpre)
        maxchoices = max(mx, maxchoices)
    return total, pairs, maxchoices


def addresses(depth):
    # Treat histories visible in a short prefix as a finite tree. A truncation
    # from its root is always visible in the same prefix. Each event E_h
    # below, however, uses the *bottom* h steps, not the top h steps.
    w, s = word_and_integral(50000)
    allowed = [set() for _ in range(depth+1)]
    for i in range(17):
        key = (w[i],)
        for k in range(1, depth+1):
            key += (2-i%2,)
            allowed[k].add(key)
            i = s[i]
    counts = []
    for group in allowed:
        num = 0
        for key in group:
            tile = bytes(key[:1])
            for color in key[1:]:
                tile = extend(tile, color)
            num += len(tile)
        counts.append(num)
    n = 3
    N = 2*3**depth
    first = Counter()
    pairs = Counter()
    events = Counter()
    decisions = {}
    for trits in product(range(3), repeat=depth):
        for last in (1, 2):
            hits = []
            for h in range(1, depth+1):
                z, v, pos = realize(trits[-h:], last)
                yes = z+(v[0],) in allowed[h] and len(v) >= 2*n and pos+n <= len(v)
                assert decisions.setdefault((trits[-h:], last), yes) == yes
                if yes:
                    hits.append(h)
                    events[h] += 1
            if hits:
                a = hits[0]
                first[a] += 1
                for h in hits[1:]:
                    k = h-a
                    z, tile, pos = realize(trits[-h:-a], 1 if trits[-a] == 0 else 2)
                    assert z+(tile[0],) in allowed[k]
                    pairs[a, k] += 1
    for (a, k), num in pairs.items():
        assert num*3**k <= first[a]*counts[k]
    assert sum(first.values()) <= sum(events.values()) <= N*depth and pairs
    return N, sum(pairs.values())


def stops(n):
    # A finite cycle of orientation distributions exercises the nonstationary
    # restart indices. Enumerate each stopped block exactly, then apply the
    # same block kernel with the phase output by its predecessor.
    probs = [F(1, 2), F(2, 5), F(1), F(3, 4), F(2, 3)]
    m = len(probs)
    def block(start):
        rows = Counter()
        frontier = [(b"\2", start, 0, F(1))]
        while frontier:
            v, j, h, p = frontier.pop()
            if 4*len(v) >= n:
                assert 2*len(v) < n and j == (start+h)%m
                rows[h] += p
                continue
            for color, prob in enumerate((probs[j], 1-probs[j]), 1):
                if not prob:
                    continue
                u = extend(v, color)
                frontier.append((u, (j+1)%m, h+1, p*prob))
        assert sum(rows.values()) == 1
        return rows
    kernels = [block(j) for j in range(m)]
    times = Counter({0: F(1)})
    for _ in range(15):
        nxt = Counter()
        for j, a in times.items():
            for h, p in kernels[j%m].items():
                nxt[j+h] += a*p
        times = nxt
        assert sum(times.values()) == 1
        visits = [sum(p*((h+m-1-i)//m) for h, p in times.items()) for i in range(m)]
        assert max(visits)-min(visits) <= 1
        assert sum(visits) == sum(j*p for j, p in times.items())
    return sum(map(len, kernels))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extended", action="store_true")
    ext = parser.parse_args().extended
    checks, transfers, mx = cuts_and_words(1750000 if ext else 420000,
                                          (48, 83, 137, 231, 392) if ext else (51, 153))
    sites, later = addresses(9 if ext else 7)
    terms = sum(stops(n) for n in (31, 77, 125, 232))
    print(f"Checked {checks} stopped windows, {transfers} transfers, at most {mx} "
          f"key/offset pairs in the sample, {sites} addresses, {later} later hits "
          f"and {terms} stopping-time entries.")
