#!/usr/bin/env python3
"""Exact exit distributions for a canonical driver and fair entering colors."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil

from tail_classes import integrate
from verify_complexity import DATA, compare
from verify_cut import law

# Coefficients of H and of the probability generating function for a low exit,
# using x=z/2 and a common denominator. None means all exits are low.
# Each row gives (H numerator, low numerator, denominator, E T, P(high)).
KERNELS = {
    (1, 1): ([1], None, [1], 1, 0),
    (1, 2): ([3, 5, 2], None, [3], 2, 0),
    (1, 3): ([3, 3, 5, 2], None, [3, -3], 4, 0),
    (1, 4): ([9, 9, 0, 10, 4, -6], [0, 0, 0, 0, 16, 8, -8],
             [9, -9, -18, 18], F(79, 12), F(1, 2)),
    (1, 5): ([9, 8, -15, -12, -4, 2, 6], [0]*7+[8],
             [9, -9, -18, 18], F(245, 72), F(35, 36)),
    (1, 6): ([3, 1], [], [3], F(7, 6), 1),
    (0, 1): ([1], None, [1, -1], 2, 0),
    (0, 2): ([3, 0, 1], [0, 0, 1, 1], [3, -6, 3], F(13, 3), F(1, 2)),
    (0, 3): ([1], [], [1, -1], 2, 1),
}
HEAD = ("maps,distance,trials,mean_num,mean_den,observed_steps,"
        "high_num,high_den,high_count,over30_num,over30_den,observed_over30,"
        "joint_tv_up_1e12")


def evaluate(poly):
    return sum(c*F(1, 2)**i for i, c in enumerate(poly))


def coefficients(trim, length):
    limit = 6 if trim else 3
    pool = ["".join(w) for n in range(1, limit+1) for w in product("12", repeat=n)]
    graph = {}
    for w in pool:
        if "111" in w or "222" in w:
            continue
        graph[w] = []
        for i in "12":
            u = integrate(w, i)[1:]
            if trim:
                u = u[:-1]
            graph[w].append(u)
    dimension = len(graph)
    assert dimension == (64 if trim else 12)
    steps, exits, denom, mean, high = KERNELS[trim, length]
    assert evaluate(steps) == mean*evaluate(denom)
    if exits is not None:
        assert evaluate(exits) == (1-high)*evaluate(denom)
    else:
        assert high == 0
    counter = {"".join(map(str, w)): v for w, v in law(length).items()}
    total = sum(counter.values())
    H, low, upper = [total], [0], [0]
    # A matrix-power scalar sequence of dimension d has recurrence order
    # at most d. Leave a full d-term zero block beyond every numerator
    # and the denominator's order, allowing an additional shift for exits.
    for j in range(1, max(70, dimension+10)+1):
        nxt = Counter()
        a = b = 0
        for w, v in counter.items():
            for u in graph[w]:
                if not u:
                    a += v
                elif len(u) > limit:
                    b += v
                else:
                    nxt[u] += v
        H.append(sum(nxt.values()))
        low.append(a)
        upper.append(b)
        assert a+b+H[-1] == 2*H[-2]
        counter = nxt
    for values, expected in [(H, steps), (low, exits)]:
        if expected is None:
            assert not any(upper)
            continue
        for j in range(len(values)):
            v = sum(d*values[j-i] for i, d in enumerate(denom) if j >= i)
            assert v == (expected[j]*total if j < len(expected) else 0), (trim, length, j)
    return { (j, tag): F(values[j], total << j)
             for tag, values in enumerate([low, upper])
             for j in range(1, len(values)) }, F(H[30], total << 30)


def observed(name, length):
    path = DATA/("split_exits.csv" if name == "FG" else "split_integers.csv")
    with path.open() as f:
        return {(int(r["exit_step"]), int(r["high"])): int(r["count"])
                for r in csv.DictReader(f)
                if r.get("map", "FG") == name and int(r["distance"]) == length}


def compare_rows():
    for (trim, length), (_, _, _, mean, high) in KERNELS.items():
        joint, late = coefficients(trim, length)
        mean, high = F(mean), F(high)
        for name in (["FG"] if trim else ["F", "G"]):
            counts = observed(name, length)
            assert counts.keys() <= joint.keys()
            trials = sum(counts.values())
            steps = sum(t*n for (t, h), n in counts.items())
            total_high = sum(n for (t, h), n in counts.items() if h)
            over = sum(n for (t, h), n in counts.items() if t > 30)
            # Total variation is one minus overlap. Missing cells have zero
            # overlap, including the entire unbounded tail.
            tv = 1-sum(min(F(n, trials), joint[key]) for key, n in counts.items())
            assert 0 <= tv < F(1, 500)
            print(name, length, mean, high, "mean", round(steps/trials, 8),
                  "TV", round(float(tv), 9))
            yield (name, length, trials, mean.numerator, mean.denominator, steps,
                   high.numerator, high.denominator, total_high, late.numerator,
                   late.denominator, over, ceil(tv*10**12))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    compare(DATA/"split_law.csv", HEAD, list(compare_rows()), args.write)
