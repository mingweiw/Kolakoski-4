#!/usr/bin/env python3
"""Exhaustive rational checks on the fair and length-tilted stopping trees."""
import argparse
from fractions import Fraction as F
from itertools import product

from verify_returns import expand


def check(h):
    q = F(3, 2)
    lengths = {(): 1}
    for j in range(1, h+1):
        for bits in product((1, 2), repeat=j):
            # A final orientation can be either 1 or 2 without changing length.
            a, b = (expand(bits[:1], bits[1:]+(c,))[0] for c in (1, 2))
            assert len(a) == len(b) == sum(expand(bits[:1], bits[1:])[0])
            assert all(x+y == 3 for x, y in zip(a, b))
            lengths[bits] = len(a)
    fair = {b: F(1, 2**len(b)) for b in lengths}
    tilted = {b: F(l, 3**len(b)) for b, l in lengths.items()}
    nodes = [b for b in lengths if len(b) < h]
    for law in (fair, tilted):
        for b in nodes:
            assert law[b] == sum(law[b+(c,)] for c in (1, 2))
    crossing_counts = []
    for law, base in ((fair, F(7, 5)), (tilted, F(8, 5))):
        if law is fair:
            v = {b: l/base**len(b) for b, l in lengths.items()}
            a, cap = q/base, 2/base
        else:
            v = {b: base**len(b)/l for b, l in lengths.items()}
            a, cap = base/q, base
        for b in nodes:
            children = [b+(c,) for c in (1, 2)]
            assert a*law[b]*v[b] == sum(law[d]*v[d] for d in children)
            assert max(v[d] for d in children) <= cap*v[b]
        for z in (F(1), F(11, 10), F(3, 2), F(2), F(10)):
            live, stop = {()}, set()
            inside = F(0)
            while live:
                b = live.pop()
                if v[b] >= z or len(b) == h:
                    stop.add(b)
                    continue
                inside += law[b]*v[b]
                live.update((b+(1,), b+(2,)))
            assert sum(law[b] for b in stop) == 1
            assert all(v[b] <= cap*z for b in stop)
            assert (a-1)*inside == sum(law[b]*v[b] for b in stop)-1
            hit = {b for b in stop if v[b] >= z}
            crossing_counts.append(len(hit))
            for event in (hit, stop-hit):
                assert (sum(tilted[b] for b in event) ==
                        sum(fair[b]*lengths[b]/q**len(b) for b in event))
            # Compare the stopped law with the direct test on full histories.
            terms = {b: max(v[b[:j]] for j in range(h+1)) for b in lengths if len(b) == h}
            assert sum(law[b] for b in hit) == sum(law[b] for b, m in terms.items() if m >= z)
            assert (1+(a-1)*inside <= cap*sum(law[b]*min(z, m) for b, m in terms.items()))
    print(f"Exact drift and stopping checks through {h} bits on {len(lengths)} nodes."
          f" First-hit counts {crossing_counts}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    check(12 if parser.parse_args().extended else 9)
