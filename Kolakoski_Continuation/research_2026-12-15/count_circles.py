#!/usr/bin/env python3
"""Count Euler samples and all shortest circular samples, modulo rotation."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from heapq import heappop, heappush
from math import comb
from pathlib import Path
from time import process_time

from canonical_cycle import actions, circle, thresholds


def trees(adjacency, root=0):
    """A cofactor of the out-Laplacian. Eliminate low degree rows first."""
    N = len(adjacency)
    rows = [{} for _ in range(N)]
    back = [set() for _ in range(N)]
    heap = []

    def update(i, j, v):
        if not v or j == root or i == root:
            return
        k = rows[i].get(j, 0) + v
        if k:
            rows[i][j] = k
            back[j].add(i)
        else:
            del rows[i][j]
            back[j].remove(i)

    def weight(i):
        return (len(rows[i])-1)*(len(back[i])-1)

    for i, row in enumerate(adjacency):
        for j, count in row.items():
            if j != i:
                update(i, i, count)
                update(i, j, -count)
    for i in range(N):
        if i != root:
            heappush(heap, (weight(i), i))
    result = Fraction(1)
    while heap:
        w, pivot = heappop(heap)
        if not rows[pivot] or weight(pivot) != w:
            continue
        diag = rows[pivot].pop(pivot)
        assert diag > 0
        result *= diag
        back[pivot].remove(pivot)
        for i in back[pivot]:
            scale = Fraction(-rows[i].pop(pivot), diag)
            for j, v in rows[pivot].items():
                update(i, j, scale*v)
            heappush(heap, (weight(i), i))
        for j in rows[pivot]:
            back[j].remove(pivot)
            heappush(heap, (weight(j), j))
        rows[pivot].clear()
        back[pivot].clear()
    assert not any(rows) and result.denominator == 1
    return result.numerator


def phase_tours(h):
    if not h:
        return 1
    x, z = actions(h)
    return trees([Counter([a, b]) for a, b in zip(x, z)])


def word_counts(sample, n):
    """Compress forced paths before taking a second cofactor."""
    size = len(sample)
    assert n <= size
    s = sample + sample[:n]
    edges = Counter(s[i:i+n] for i in range(size))
    outgoing = {}
    for u, count in edges.items():
        outgoing.setdefault(u[:-1], []).append((u[1:], count))
    branches = {u: i for i, u in enumerate(u for u, a in outgoing.items() if len(a)==2)}
    assert branches
    compressed = [Counter() for _ in branches]
    choices = Fraction(1)
    for u, i in branches.items():
        x, y = (v for _, v in outgoing[u])
        choices *= Fraction(comb(x+y, x), x+y)
        for v, count in outgoing[u]:
            while v not in branches:
                (v, _), = outgoing[v]
            compressed[i][branches[v]] += count
    cycles = choices*trees(compressed)
    assert cycles > 0 and cycles.denominator == 1
    return len(edges), len(branches), cycles.numerator


def data(stop):
    start = 1
    for h, end in thresholds():
        if h > stop:
            break
        digits = bytes(circle(h))
        tours = phase_tours(h)
        previous = None
        for n in sorted({start, end}):
            words, branches, value = word_counts(digits, n)
            assert value >= tours and (previous is None or previous >= value)
            yield h, n, len(digits), words, branches, tours, value
            previous = value
        start = end+1


HEADER = "height,length,period,words,branches,tours,all_circles"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stop", type=int, default=8)
    p.add_argument("--write", action="store_true")
    p.add_argument("--table", type=Path, default=Path(__file__).parent/"data/circles.csv")
    args = p.parse_args()
    if args.write:
        with args.table.open("w") as f:
            print(HEADER, file=f)
            for row in data(args.stop):
                print(*row, sep=",", file=f, flush=True)
                print("height %d length %d branches %d CPU %.3f" %
                      (row[0], row[1], row[4], process_time()), flush=True)
    else:
        with args.table.open() as f:
            assert next(f).strip() == HEADER
            got = list(csv.reader(f))
        found = [list(map(str, r)) for r in data(args.stop)]
        assert found == [r for r in got if int(r[0]) <= args.stop]
        print(f"{len(found)} exact circuit and word counts through height {args.stop}.")


if __name__ == "__main__":
    main()
