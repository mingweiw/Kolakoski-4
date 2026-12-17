#!/usr/bin/env python3
"""A small graph for all shortest circular samples at the upper end of a range."""
from collections import Counter
import csv
from pathlib import Path

from canonical_cycle import DATA, actions
from count_circles import trees


def regimes():
    previous = 0
    with (DATA/"strong_levels.csv").open() as f:
        for r in csv.DictReader(f):
            h = int(r["j"])+1
            yield h, previous+2, int(r["minimum"])+1
            previous = int(r["maximum"])


def middle(a, phase, d):
    """Length of the shortest lift of a three-letter word with this middle site."""
    w = [a]
    pos = 0
    for _ in range(d):
        # Colors use bits 0 and 1. The supplied phase is at the middle cut.
        start = (phase ^ pos) & 1
        pos = 1+sum(w[:pos])
        w = ([2-start] +
             [1+(start ^ (i&1)) for i, v in enumerate(w) for _ in range(v)] +
             [1+(start ^ (len(w)&1))])
        phase >>= 1
    return len(w)+2


def masks(h):
    return [middle(1+(v&1), v//2, h-1) for v in range(1 << h)]


def graph(h, protected):
    x, z = actions(h-1)
    stay = [2*(x, z)[v&1][v//2]+(v&1) for v in range(1 << h)]
    switch = [u^1 for u in stay]
    assert sorted(stay) == sorted(switch) == list(range(1 << h))
    adj = []
    for v, (s, f) in enumerate(zip(stay, switch)):
        r = switch[s] if protected[s] else s
        # At height one a forced double ends at the same vertex as a
        # singleton. Keep the two choices distinct in the tour count.
        row = {f: 2-int(protected[v])}
        row[r] = row.get(r, 0)+1
        adj.append(row)
    incoming = Counter()
    for row in adj:
        incoming.update(row)
    assert [incoming[i] for i in range(len(adj))] == [sum(r.values()) for r in adj]
    return adj


def count(h, n):
    lengths = masks(h)
    protected = [m <= n for m in lengths]
    return trees(graph(h, protected)), protected.count(False)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("height", type=int)
    p.add_argument("length", type=int)
    args = p.parse_args()
    for h, begin, end in regimes():
        if h == args.height and begin <= args.length <= end:
            value, missing = count(h, args.length)
            print(f"{value} circles up to rotation. {missing} unprotected vertices.")
            break
    else:
        p.error("no matching height and window size in the graph range")
