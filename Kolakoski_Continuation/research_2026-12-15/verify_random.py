#!/usr/bin/env python3
"""Exact checks for the independent-driver model and its address projections."""
import argparse
from collections import Counter
from itertools import product
from math import comb

from verify_returns import expand


def descents(h):
    phases = list(product((1, 2), repeat=h))
    counts = [Counter() for k in range(h+1)]
    total = 0
    for seed in (1, 2):
        for phase in phases:
            full = expand((seed,), phase)[0]
            total += len(full)
            for k in range(h+1):
                middle = expand((seed,), phase[:h-k])[0]
                bottom = phase[h-k:]
                output = []
                for a in middle:
                    counts[k][a, bottom] += 1
                    part, bottom = expand((a,), bottom)
                    output.extend(part)
                assert tuple(output) == full
                assert len(middle) <= 2**(h-k)
    for k, hist in enumerate(counts):
        assert len(hist) == 2**(k+1) and set(hist.values()) == {3**(h-k)}
    assert total == 2*3**h
    print(f"All splits of {2**(h+1)} oriented tiles, {total} marked addresses")


def moves(h):
    phases = list(product((1, 2), repeat=h))
    index = {p: i for i, p in enumerate(phases)}
    return [2*index[expand((a,), p)[1]] for p in phases for a in (1, 2)]


def return_counts(step, start, length):
    # Numerators for j fresh fair bits on a chain with the first state fixed.
    ans, first = [1], [0]
    p = [0]*len(step)
    p[start] = 1
    q = p[:]
    for j in range(1, length+1):
        u, v = [0]*len(step), [0]*len(step)
        for i, b in enumerate(step):
            for t in (b, b+1):
                u[t] += p[i]
                v[t] += q[i]
        ans.append(u[start])
        first.append(v[start])
        assert not j % 2 or not u[start]
        assert ans[j] == sum(first[k]*ans[j-k] for k in range(1, j+1))
        v[start] = 0
        p, q = u, v
        # Last visit, including a possible visit at time zero.
        assert sum(ans[k]*(2**(j-k)-sum(first[l]*2**(j-k-l)
                   for l in range(1, j-k+1))) for k in range(j+1)) == 2**j
    return ans


def census(h):
    step = moves(h)
    n = len(step)
    assert sorted(step) == [2*(i//2) for i in range(n)]
    order = 4
    exact = [[0]*n for _ in range(order)]
    mass = n*2**(n-1)
    paths = [return_counts(step, x, n-1) for x in range(n)]
    for x, row in enumerate(paths):
        assert row == paths[x ^ 2]  # hidden terminal color
        values = [1]+[0]*(n-1)
        for j in range(order):
            exact[j][x] = sum((n-s)*a*2**(n-1-s) for s, a in enumerate(values))
            values = [sum(values[s-d]*row[d] for d in range(1, s+1)) for s in range(n)]
        assert exact[0][x] == mass

    # Enumerate all initial phases and all driver lists, counting each set
    # of selected times when its final member arrives. For an internal prefix
    # multiply by the number of completions.
    observed = [[0]*n for _ in range(order)]
    count = [0]*n

    def walk(x, left):
        for j in range(min(order, count[x]+1)):
            observed[j][x] += comb(count[x], j) << left
        if left:
            count[x] += 1
            walk(step[x], left-1)
            walk(step[x]+1, left-1)
            count[x] -= 1

    for x in range(n):
        walk(x, n-1)
    assert observed == exact
    print(f"Height {h}, {mass} trajectories, renewal and visit moments through order {order}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    descents(10 if args.extended else 7)
    for j in range(1, 4 if args.extended else 3):
        census(j)
