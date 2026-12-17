#!/usr/bin/env python3
"""Merge phase ranges, replay witnesses and check exact circular means."""
import argparse
import bisect
from collections import Counter
import csv
from functools import lru_cache
from itertools import groupby
from pathlib import Path

from canonical_cycle import DATA, circle, thresholds
from verify import literal_tile, size
from verify_circles import height, step_colors

DEPTHS = (0, 2, 3, 5, 6, 8, 10, 11, 13, 15, 16, 18)
EXTREMES = (("min1", "a"), ("max1", "b"), ("min2", "c"), ("max2", "e"))
BASE = "h d b first past span sites loss1 loss2".split()
COLUMNS = BASE + [k for name, key in EXTREMES for k in (name, "phase_"+key, "driver_"+key)]
TABLE = DATA/"circle_census.csv"


def read(path):
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == COLUMNS
        for row in reader:
            yield {k: v if k.startswith("driver") else int(v) for k, v in row.items()}


@lru_cache(maxsize=None)
def step(h, x, a):
    # Evaluate the literal trits and determine the exiting colors separately.
    return literal_tile(2*x+a-1, h), step_colors(a, h, x)


def replay(r):
    h, d = r["h"], r["d"]
    assert d == DEPTHS[h] and r["b"] == dict(thresholds())[d]-1
    assert 0 <= r["first"] < r["past"] <= (1 << (h-1))
    assert 0 < r["span"] <= r["b"]
    length = size(h)
    assert 0 <= r["loss2"] <= r["loss1"] <= length*r["sites"]
    assert r["min1"] <= r["min2"] and r["max1"] <= r["max2"] <= length
    for cap in [1, 2]:
        mi, ma = (r[k+str(cap)] for k in ("min", "max"))
        assert 0 < mi <= ma <= length
    for k, a in EXTREMES:
        phase = r["phase_"+a]
        word = r["driver_"+a]
        assert 0 <= phase < 1 << h and 0 < len(word) <= r["span"]
        assert set(word) <= set("12") and height(word)[0] <= d
        raw = []
        for c in word:
            tile, phase = step(h, phase, int(c))
            raw.extend(tile)
        assert len(raw)-len(tile) < length <= len(raw)
        n = Counter(raw[:length])
        assert sum(min(int(k[-1]), t) for t in n.values()) == r[k], (h, k)


def aggregate(chunk):
    h = chunk[0]["h"]
    r = dict(chunk[0])
    last = 0
    for row in chunk:
        assert row["first"] == last, (h, last, row["first"])
        last = row["past"]
        replay(row)
    assert last == 1 << (h-1)
    r["past"] = last
    r["span"] = max(row["span"] for row in chunk)
    for key in ("sites", "loss1", "loss2"):
        r[key] = sum(row[key] for row in chunk)
    assert r["sites"] == 3**(h+r["d"])
    for k, a in EXTREMES:
        which = min if k.startswith("min") else max
        w = which(chunk, key=lambda x: x[k])
        for key in (k, "phase_"+a, "driver_"+a):
            r[key] = w[key]
        mean = r["sites"]*size(h) - r["loss"+k[-1]]
        assert (r[k]*r["sites"] <= mean if which == min else r[k]*r["sites"] >= mean)
    step.cache_clear()
    return r


def direct(r):
    # Use the opposite circuit. Include both choices of the last color.
    # Count offset by offset without assuming that extrema occur at cuts.
    h, d, b = (r[k] for k in ("h", "d", "b"))
    width = size(h)
    seed = bytes(circle(d, True))
    length = cost1 = cost2 = span = 0
    min1 = min2 = width
    max1 = max2 = 0
    driver = seed+seed[:b+1]
    for phase in range(1 << h):
        raw = []
        cuts = [0]
        for a in driver:
            tile, phase = step(h, phase, a)
            raw.extend(tile)
            cuts.append(len(raw))
        border = cuts[len(seed)]
        assert len(raw) >= border+width
        length += border
        for i in range(len(seed)):
            span = max(span, bisect.bisect_left(cuts, cuts[i]+width)-i)
        counts = [0]*width
        for z in raw[:width]:
            counts[z] += 1
        c1 = sum(t > 0 for t in counts)
        c2 = sum(min(t, 2) for t in counts)
        for i in range(border):
            cost1 += width-c1
            cost2 += width-c2
            if c1 < min1:
                min1 = c1
            if c1 > max1:
                max1 = c1
            if c2 < min2:
                min2 = c2
            if c2 > max2:
                max2 = c2
            x, y = raw[i], raw[i+width]
            counts[x] -= 1
            c1 -= counts[x] == 0
            c2 -= counts[x] < 2
            c1 += counts[y] == 0
            c2 += counts[y] < 2
            counts[y] += 1
    step.cache_clear()
    assert (min1, max1, min2, max2) == tuple(r[k] for k, a in EXTREMES), h
    assert (length, cost1, cost2, span) == (2*r["sites"], 2*r["loss1"], 2*r["loss2"], r["span"]), h
    return length


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--merge", nargs="+", type=Path, help="combine these C++ outputs")
    p.add_argument("--write", action="store_true", help="write merged rows to --table")
    p.add_argument("--table", type=Path, default=TABLE)
    p.add_argument("--through", type=int, default=len(DEPTHS)-1)
    p.add_argument("--extended", action="store_true")
    a = p.parse_args()
    if a.write and not a.merge:
        p.error("--write requires --merge")
    rows = sorted((r for path in a.merge or [a.table] for r in read(path)),
                  key=lambda r: (r["h"], r["first"]))
    merged = [aggregate(list(g)) for h, g in groupby(rows, key=lambda r: r["h"])]
    assert [r["h"] for r in merged] == list(range(1, a.through+1))
    literal = sum(direct(r) for r in merged if r["h"] <= (5 if a.extended else 3))
    if a.write:
        with a.table.open("w", newline="") as f:
            out = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
            out.writeheader()
            out.writerows(merged)
    assert list(read(a.table)) == merged
    print(f"{len(rows)*4} circular witnesses verified. {literal:,} independent site windows.")
    print("h  span   minimum    mean    maximum   minimum    mean    maximum")
    for r in merged:
        length = size(r["h"])
        values = []
        for k in ("1", "2"):
            values.extend((r["min"+k]/length, 1-r["loss"+k]/(length*r["sites"]), r["max"+k]/length))
        print(f"{r['h']:2d} {r['span']:5d}", *(f"{v:.6f}" for v in values))


if __name__ == "__main__":
    main()
