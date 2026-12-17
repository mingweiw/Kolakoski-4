#!/usr/bin/env python3
"""Produce one genuine smooth extension per eligible cyclic class."""
import argparse
from collections import Counter
from itertools import groupby


def smooth(w):
    while len(w) > 1:
        lengths = [sum(1 for _ in g) for _, g in groupby(w)]
        if max(lengths) > 2:
            return False
        if lengths[-1] == 1:
            lengths.pop()
        if lengths and lengths[0] == 1:
            lengths.pop(0)
        w = "".join(map(str, lengths))
    return True


def signature(w):
    # A rotation changes the phase by the bijective motion
    # along the rotated prefix. Reversal complements all bits.
    return min(t[i:]+t[:i] for t in (w, w[::-1]) for i in range(len(w)))


def stems(stop):
    words = [""]
    for n in range(1, stop + 2):
        words = [w+c for w in words for c in "12" if smooth(w+c)]
        if n >= 3 and n % 2:
            sizes = Counter()
            first = {}
            for w in words:
                if w[0] == w[-1]:
                    s = signature(w[:-1])
                    sizes[s] += 1
                    first.setdefault(s, w[:-1])
            for s, size in sizes.items():
                yield first[s], size


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stop", type=int)
    args = parser.parse_args()
    if args.stop < 2 or args.stop % 2:
        parser.error("use an even maximum lag of at least 2")
    for w, count in stems(args.stop):
        print(w, count)
