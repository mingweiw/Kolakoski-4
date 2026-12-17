#!/usr/bin/env python3
"""Finite embedding, minimum growth and overlap checks for growth_support.md."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product

from verify_complexity import DATA, rows, extend
from verify_coverage import direct_words
from verify_observations import word_and_integral


def integrate(v, code):
    for s in code:
        v = extend(v, s)
    return v


def force(layers, limit):
    """Find an instruction block placing each target at the start of a trajectory."""
    # The target can be internal to the expansion of the initial digit.
    unseen = set().union(*layers)
    prefix = [b"\1", b"\2", b"\2\1", b"\1\2\2", b"\2\2\1\1\2"]
    amount = len(unseen)
    for h in range(limit+1):
        for colors in product((1, 2), repeat=h):
            w = integrate(b"\2", colors)
            for n in range(1, min(len(w), len(layers))+1):
                for i in range(len(w)+1-n):
                    z = w[i:i+n]
                    if z in unseen:
                        for v in prefix:
                            assert integrate(v, (2, *colors))[i:i+n] == z
                        unseen.remove(z)
            if not unseen:
                print(f"Forced all {amount} smooth targets of length up to {len(layers)}"
                      f" from {len(prefix)} inputs using blocks of length at most {h+1}")
                return
    raise AssertionError(f"need deeper forced expansions for {len(unseen)} remaining targets")


def estimates(layers, height):
    word, _ = word_and_integral(8200)
    word = bytes(word[:8192])
    grid = [r for r in rows(DATA/"seed_levels.csv") if int(r["h"]) <= height]
    assert len(grid) == height
    counts = [Counter(word[i:i+n] for i in range(len(word)+1-n))
              for n in range(1, len(layers)+1)]
    ends = [len(word)]
    for _ in range(height):
        word = extend(word, 2)
        ends.append(len(word))
    comparisons = 0
    for n, level in enumerate(layers, 1):
        counter = counts[n-1]
        assert counter.keys() <= level
        for z in level:
            # The two children have opposite digits. Recursing with one more
            # hidden orientation tests both continuation branches.
            frontier = [z]
            for j, row in enumerate(grid, 1):
                widths = list(map(sum, frontier))
                m, M = min(widths), max(widths)
                assert m*counter[z] <= n*ends[j]
                assert M <= n*int(row["maximum"])
                if 2 in z:
                    assert m >= z.count(2)*int(row["minimum"])
                else:
                    # The singleton can stay 1. The word 11 grows after
                    # its first step and is covered by the general test.
                    if z == b"\1":
                        assert m == 1
                if z == b"\2":
                    assert (m, M) == (int(row["minimum"]), int(row["maximum"]))
                if j < height:
                    frontier = [extend(v, s) for v in frontier for s in (1, 2)]
                comparisons += 1
    print(f"Checked {comparisons} minimum, maximum and occurrence bounds through height {height}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("keep assertions enabled")
    p = ArgumentParser(description=__doc__)
    p.add_argument("--length", type=int, default=10)
    p.add_argument("--height", type=int, default=8)
    p.add_argument("--limit", type=int, default=17)
    args = p.parse_args()
    levels = list(direct_words(args.length))
    force(levels, args.limit)
    estimates(levels, args.height)
