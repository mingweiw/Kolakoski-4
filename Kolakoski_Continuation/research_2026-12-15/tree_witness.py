#!/usr/bin/env python3
"""Read the odd-circle key census, reconstruct guarded words and check the anchors."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path
import sys

from verify_tree_averages import load, testword, validate, rows, DATA


def anchor(word):
    steps = []
    while len(word) > 1:
        runs = [(c, sum(1 for _ in group)) for c, group in groupby(word)]
        assert all(1 <= n <= 2 for _, n in runs)
        left = int(runs[0][1] == 1)
        stop = len(runs)-int(runs[-1][1] == 1)
        steps.append(runs[left:stop])
        word = bytes(n for _, n in steps[-1])
    assert len(word) == 1
    key = word[0]-1
    pos = 0
    for j, retained in enumerate(reversed(steps), 1):
        assert pos < len(retained)
        key += (retained[pos][0]-1) << j
        pos = int(retained[0][1] == 1) + sum(n for _, n in retained[:pos])
    return len(steps), key, pos


def recover(h, key):
    v = testword(1+(key & 1), h, key >> 1)
    assert anchor(v)[:2] == (h, key)
    return v


def error(n, t):
    low, high = t[7], t[9]
    factor = 2*3**t[1]
    return F(max(n-factor*low, factor*high-n), n)


def report(tables, full, last):
    if not full:
        print("j,length,all_through,min_count,max_count,missing_next,error_at_j,h_even,error_even")
    seen = set()
    for j in range(1, last+1):
        d, n = tables[j]
        a = max(h for h in d if d[h][7] > 0)
        missed = d[a+1][2]-d[a+1][6] if a+1 in d else ""
        h = 2*(49998*j//100000)
        if not full:
            print(j, n, a, d[a][7], d[a][9], missed, error(n, d[j]), h, error(n, d[h]), sep=",")
        else:
            for depth, t in d.items():
                for k in (t[8], t[10]):
                    if (depth, k) not in seen:
                        recover(depth, k)
                        seen.add((depth, k))
    if full:
        print(f"Reconstructed {len(seen)} distinct extremal words through circle {last}")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--census", type=Path, default=DATA/"tree_incidence.csv")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="check all recorded witnesses")
    mode.add_argument("--word", nargs=3, metavar=("J", "H", "min|max"),
                      help="write one extremal word to standard output")
    opt = p.parse_args()
    circles = rows("odd_circles", "j,length,sum,excess")
    table = validate(load(opt.census), circles)
    last = max(j for j, _ in table)
    tables = {j: ({k:t for (i,k),t in table.items() if i == j}, circles[j][1])
              for j in range(1, last+1)}
    if opt.word:
        j, h, end = opt.word
        j, h = int(j), int(h)
        if (j, h) not in table or end not in ("min", "max"):
            p.error("use a recorded (J,H) and min or max")
        t = table[j, h]
        a = 7 if end == "min" else 9
        count, key = t[a:a+2]
        v = recover(h, key)
        print(f"key {key}, length {len(v)}, left margin {anchor(v)[2]}, cyclic count {count}, "
              f"canonical probability 1/{2*3**h}", file=sys.stderr)
        print("".join(map(str, v)))
    else:
        report(tables, opt.check, last)
