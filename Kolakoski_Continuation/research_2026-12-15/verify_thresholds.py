#!/usr/bin/env python3
"""Literal finite tests for ray_offsets.md and threshold_paths.md."""
import argparse
from bisect import bisect_right
from collections import Counter
from itertools import accumulate, groupby, product

from verify_returns import expand


def fibers(last):
    # A history contains a seed and k-1 colors. Its final position chooses
    # one of the L_k trit lists giving this history, in descendant order.
    lengths = {(): 1}
    codes = {(): ()}
    lists = tests = 0
    for k in range(1, last+1):
        for history in product((1, 2), repeat=k):
            w = (history[0],)
            paths = [()]
            for color in history[1:]:
                paths = [u+(trit,) for a, u in zip(w, paths)
                         for trit in ((0,) if a == 1 else (1, 2))]
                w, _ = expand(w, (color,))
            fibers = [u+(trit,) for a, u in zip(w, paths)
                      for trit in ((0,) if a == 1 else (1, 2))]
            lengths[history] = sum(w)
            assert len(fibers) == lengths[history]
            for ts in fibers:
                assert ts not in codes
                codes[ts] = history
            for i in range(1, k+1):
                m = Counter(ts[:i] for ts in fibers)
                assert sum(1 for _ in groupby(ts[:i] for ts in fibers)) == len(m)
                for ts in fibers:
                    assert m[ts[:i]] == lengths[codes[ts[i:]]]
                    tests += 1
            lists += len(fibers)
        assert lists == (3**(k+1)-3)//2
    print(f"All {lists} trit lists through height {last}, {tests} conditional masses")


def reciprocal(word):
    value = 1
    while len(word) >= 2:
        v = tuple(len(tuple(g)) for _, g in groupby(word))
        assert max(v) <= 2
        word = v[int(v[0] == 1):len(v)-int(v[-1] == 1)]
        value *= 3
    return value << len(word)


def thresholds(last):
    tests = 0
    # The initial endpoint is at most 4. Add a right margin so the
    # literal test includes the final site after each one-site extension.
    # Three sites of margin expand to at least four before that extension.
    for w in product((1, 2), repeat=5):
        if any(len(tuple(g)) >= 3 for _, g in groupby(w)):
            continue
        w += (3-w[-1], w[-1])*2
        for j in range(1, last+1):
            for phi in product((1, 2), repeat=j):
                cuts = []
                ray = w
                tile = 1
                for c in phi:
                    bounds = tuple(accumulate(ray, initial=0))
                    cuts.append(bounds)
                    tile = bounds[tile]
                    ray, _ = expand(ray, (c,))
                for offset in range(tile):
                    a = offset
                    for bounds in reversed(cuts):
                        a = bisect_right(bounds, a+1)-1
                    assert 0 <= a <= 3
                    for c in (1, 2):
                        b = a+c-1
                        word = w[:b]
                        for bounds, color in zip(cuts, phi):
                            b = bounds[b]+1
                            new, out = expand(word, (color,))
                            word = new+out
                            assert len(word) == b
                        assert word == ray[:b] and offset+1 <= b < len(ray)
                        level = c*3**j
                        assert reciprocal(ray[offset:b]) <= level
                        assert reciprocal(ray[offset:b+1]) > level
                        tests += 1
    print(f"Both sides of {tests} threshold crossings through height {last}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--height", type=int, default=7)
    p.add_argument("--windows", type=int, default=5)
    args = p.parse_args()
    fibers(args.height)
    thresholds(args.windows)
