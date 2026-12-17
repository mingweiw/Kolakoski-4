#!/usr/bin/env python3
"""Check sign censuses and explicit positions of maximum multiplicities."""
from array import array
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path

from verify import HERE, read, size, table


def word_and_integral(end):
    w = bytearray([2, 2])
    s = array("I", [0, 2])
    i = 1
    while len(w) <= end:
        w.extend([2 - i % 2]*w[i])
        s.append(len(w))
        i += 1
    return w, s


def sign_rows(path, direct):
    with path.open() as f:
        rows = {(int(r["N"]), r["word"]): [int(v) for k, v in r.items() if k not in ("N", "word")]
                for r in csv.DictReader(f)}
    last = max(n for n, _ in rows)
    assert len(rows) == 2*(last+1)
    for n in range(last+1):
        # Appending the initial 1 shifts the balance down by one.
        # In particular balance +1 in W is exactly balance 0 in K.
        a, b = rows[n, "W"], rows[n, "K"]
        assert a[1] == b[1]+b[2] and b[3] == 1+a[2]+a[3]
        assert b[6] <= a[6] and a[8] <= b[8]
        for end, _, z, _, first, final, up, i, down, k in (a, b):
            if z:
                assert 2*(z-1) <= final-first
                assert max(up, down) >= max(first-1, end-final)
            for width, start in ((up, i), (down, k)):
                if not width:
                    continue
                assert start%2 == 1
                if start+width <= end:
                    assert width%2 == 1 and start+width <= final
                else:
                    assert start == final+1
    upto = min(direct, last)
    w, _ = word_and_integral(size(upto))
    for name, offset in (("W", 0), ("K", 1)):
        pos = zero = neg = balance = first = final = 0
        positive = negative = start_up = start_down = best_up = best_down = 0
        j = 0
        for n in range(last+1):
            record = rows[n, name]
            end, p, z, m, f, l, up, i, down, k = record
            assert end == size(n)+offset == p+z+m
            assert 0 <= up <= p and 0 <= down <= m
            assert i+up <= end+1 and k+down <= end+1
            assert (not up) == (not i) and (not down) == (not k)
            if z:
                assert 0 < f <= l <= end and f%2 == l%2 == 0
            else:
                assert f == l == 0
            if n:
                prior = rows[n-1, name]
                for q in (1,2,3,5,6,8):
                    assert record[q] >= prior[q]
            if n > upto:
                continue
            while j < end:
                digit = 1 if j < offset else w[j-offset]
                j += 1
                balance += 2*digit-3
                if balance > 0:
                    pos += 1
                    positive += 1
                    negative = 0
                    if positive > best_up:
                        best_up, start_up = positive, j-positive+1
                elif balance < 0:
                    neg += 1
                    negative += 1
                    positive = 0
                    if negative > best_down:
                        best_down, start_down = negative, j-negative+1
                else:
                    zero += 1
                    first = first or j
                    final = j
                    positive = negative = 0
            assert record == [j, pos, zero, neg, first, final, best_up, start_up, best_down, start_down]
    print(f"sign census checked through N = {last}, including every literal prefix through N = {upto}")


def positions(data, path, direct):
    g = table(data / "global.csv")
    targets = defaultdict(dict)
    with (data / "witnesses.csv").open() as f:
        for r in csv.DictReader(f):
            targets[int(r["N"])][int(r["key"])] = (int(r["length"]), int(r["offset_stop"]))
    occurrences = defaultdict(list)
    for r in read(path):
        occurrences[r["N"]].append(r)
    assert set(occurrences) == set(targets) == set(g)
    w, s = word_and_integral(size(min(max(occurrences), direct)))
    for n, rows in occurrences.items():
        prior = -1
        matched = Counter()
        for r in rows:
            key = r["key"]
            length, stop = targets[n][key]
            matched[key] += 1
            j, x = r["driver_ordinal"], r["start"]
            assert r["copy"] == matched[key] and 0 <= x < size(n) and prior < j <= g[n]["complete_driver"]
            assert r["length"] == length and r["kept"] == min(length, size(n)-x) >= stop
            if j == g[n]["complete_driver"]:
                assert key == g[n]["tail_key"] and r["kept"] == g[n]["tail"]
            if prior >= 0:
                assert prev_end <= x
            if n <= direct:
                position = j
                actual = w[j]-1
                for h in range(1, n+1):
                    actual |= (1-position%2) << h
                    position = s[position]
                assert (actual, position) == (key, x)
            prior, prev_end = j, x + length
        assert matched == Counter({key: g[n]["max_n"] for key in targets[n]})
    print(f"checked {sum(map(len, occurrences.values()))} maximum-type occurrences at {len(occurrences)} heights")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--signs", type=Path, default=HERE / "data" / "signs.csv")
    p.add_argument("--positions", type=Path, default=HERE / "data" / "positions.csv")
    p.add_argument("--direct", type=int, default=12)
    args = p.parse_args()
    if not 2 <= args.direct <= 17:
        p.error("use --direct 2 through 17")
    sign_rows(args.signs, args.direct)
    positions(HERE / "data", args.positions, args.direct)
