#!/usr/bin/env python3
"""Finite checks for the arithmetic, repetition and aligned-block arguments."""
import argparse
from collections import defaultdict
import csv
from itertools import groupby
from pathlib import Path

from verify_observations import word_and_integral

DATA = Path(__file__).resolve().parent / "data"


def read(name):
    with (DATA/name).open() as stream:
        return list(csv.DictReader(stream))


def first_power(q, b, limit=2000):
    num = den = upper = power = 1
    u = 0
    for s in range(1, limit+1):
        num *= 3*q-1
        den *= 2*q
        upper *= 3*q+1
        if b:
            while power*den < num:
                power *= b
                u += 1
        else:
            power = (num+den-1)//den
        if power*den <= upper:
            return s, u if b else power
    raise ValueError((q, b, limit))


def periods():
    q = {int(r["q"]) for r in read("slope_summary.csv")}
    q.update(int(r["q"]) for r in read("fixed_summary.csv") if r["mode"] == "stack_fixed")
    assert 8192 in q
    cases = {8192: ((14, 292), (53, 31), (84, 31), (159, 28)),
             32000: ((18, 1478), (306, 179), (401, 148), (460, 81))}
    for scale in sorted(q.intersection(cases)):
        found = tuple(first_power(scale, b) for b in (0, 2, 3, 10))
        assert found == cases[scale]
        print(f"Q={scale}, first integer and powers of 2, 3, 10 as (period, integer or exponent) {found}")
    counts = read("types.csv")
    assert int(counts[-1]["N"]) >= 33
    assert int(counts[31]["present_complete"]) == 10859669901


def expansion(key, depth):
    word = bytes([1+(key & 1)])
    for j in range(1, depth+1):
        color = 1+((key >> j) & 1)
        out = bytearray()
        for digit in word:
            out.extend([color]*digit)
            color = 3-color
        word = bytes(out)
    return word


def recover(block, site, depth):
    """Reconstruct the marked address using raw digits and trimmed derivatives."""
    current = block
    colors, places = [], []
    for _ in range(depth):
        runs = [(a, sum(1 for _ in g)) for a, g in groupby(current)]
        l, r = int(runs[0][1] == 1), len(runs)-int(runs[-1][1] == 1)
        pos = 0
        for i, (digit, width) in enumerate(runs):
            if pos+width > site:
                assert l <= i < r
                colors.append(digit)
                places.append((current, pos))
                site = i-l
                break
            pos += width
        else:
            raise AssertionError("lost marked site")
        current = bytes(length for _, length in runs[l:r])
    key = current[site]-1
    a = site
    for j, ((word, mark), digit) in enumerate(zip(reversed(places), reversed(colors)), 1):
        a = int(word[0] != word[1])+sum(current[:a])
        assert a <= mark
        assert 1 <= digit <= 2
        key |= (word[a]-1) << j
        current = word
    return key, a


def test_blocks(rows):
    """Check the bit census from the C++ program by reading the literal words."""
    for r in csv.DictReader(rows):
        n, h, _, longest, B, offset, count, bins, occupied, checksum = map(int, r.values())
        assert n <= 5000000 and h <= 13 and count == n//B-1 and offset == B//2
        widths = [len(expansion(k, h)) for k in range(2 << h)]
        assert max(widths) == longest and sum(widths) == 2*3**h == bins
        start = [0]
        for w in widths:
            start.append(start[-1]+w)
        word = bytes(word_and_integral(n)[0][:n])
        addresses = {}
        for i in range(1, n//B):
            pair = []
            for delta in (0, 1):
                block = word[i*B-delta:(i+1)*B-delta]
                k, pos = recover(block, offset+delta, h)
                j = offset+delta-pos
                assert 0 <= j < widths[k]
                assert block[pos:pos+widths[k]] == expansion(k, h)
                code = start[k]+j
                assert addresses.setdefault((delta, block), code) == code
                pair.append(code)
            assert pair[0] == pair[1]
        used = set(addresses.values())
        assert (len(used), sum(used) % (1 << 64)) == (occupied, checksum)
        print(f"{count} aligned blocks at width {B} agree in W and K with the address bitmap")


def graph_test(n, h):
    """Test return splitting and exact lifting on a finite sample graph."""
    w, S = word_and_integral((n+128) << h)
    word = bytes(w)
    k = 7
    vertices = [word[i:i+k] for i in range(n+1)]
    outgoing = defaultdict(set)
    for x, y in zip(vertices, vertices[1:]):
        outgoing[x].add(y)
    branches = {x for x in vertices if len(outgoing[x]) == 2}
    assert branches and all(outgoing[x] for x in vertices)
    lengths = {}
    for b in branches:
        for y in outgoing[b]:
            u, count = y, 1
            while u not in branches:
                assert count <= len(outgoing)
                u, = outgoing[u]
                count += 1
            lengths[b, y] = count
    assert len(lengths) == 2*len(branches)
    # Counts of edges in prefixes make it unnecessary to traverse each closed walk.
    edges = {edge: i for i, edge in enumerate(lengths)}
    hits = [0]*len(edges)
    seen = {}
    tests = lifts = 0
    for p in range(n):
        x = vertices[p]
        if x in seen:
            a, prev = seen[x]
            diff = [b-c for b, c in zip(hits, prev)]
            assert max(diff)*k <= k+14*(p-a)
            assert sum(v*d for v, d in zip(diff, lengths.values())) == p-a
            assert p-a > k/14
            tests += 1
        seen[x] = (p, tuple(hits))
        if x in branches:
            hits[edges[x, vertices[p+1]]] += 1

    for height in range(1, h+1):
        seen = {}
        for p in range(n):
            m = p
            colors = []
            for _ in range(height):
                colors.append(2-(m & 1))
                m = S[m]
            key = (word[p:p+k+3], tuple(colors))
            if key in seen:
                a, b, c, d = seen[key], seen[key]+k+3, p, p+k+3
                for j in range(height):
                    assert (a-c) % 2 == 0
                    a, b, c, d = S[a], S[b], S[c], S[d]
                    assert word[a:b] == word[c:d]
                    assert 14*(c-a) > b-a
                    lifts += 1
            seen[key] = p
            x = (w[p]-1)+sum((i-1)<<j for j, i in enumerate(colors, 1))
            y = p+1
            for _ in range(height):
                y = S[y]
            assert expansion(x, height) == word[m:y]
    assert tests and lifts
    print(f"{tests} closed walks, {lifts} phase-matched lift steps and {n*h} tile identities agreed")


def large():
    bounds = {int(r["h"]): int(r["max_length"]) for r in read("tile_bounds.csv")}
    rows = read("automaton_blocks.csv")
    assert {int(r["block"]) for r in rows} == {2**17, 3**11, 10**5}
    for r in rows:
        n, h, driver, longest, B, off, count, bins, occupied, checksum = map(int, r.values())
        assert n == 2*3**33 and h == 22 and driver > 0
        assert bounds[h] == longest and off == B//2
        assert off >= 3*longest and B-off >= 3*longest+2
        assert n//B-1 == count and bins == 2*3**h
        assert 2**35 < occupied <= min(count, bins) and 0 <= checksum < 2**64
        print(f"At block size {B}, {occupied} distinct addresses among {count} sampled blocks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--large", action="store_true")
    options = parser.parse_args()
    periods()
    graph_test(10000 if options.extended else 1800, 6 if options.extended else 4)
    if options.large:
        large()
