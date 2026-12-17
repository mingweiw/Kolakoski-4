#!/usr/bin/env python3
"""Check exact cylinder return counts and make a first-return summary.

Uses only the standard library. The independent small cases enumerate marked
tiles, append a virtual neighbor and directly expand every tested word in
every orientation. There are no derivative probabilities or lookup tables
in that calculation.
"""
import argparse
import csv
import io
import itertools
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = 2 * 3**24


def expand(word, phases):
    exit_colors = []
    for color in phases:
        # Words here are tuples of the actual digits 1 and 2.
        new = []
        for digit in word:
            new.extend([color] * digit)
            color = 3 - color
        exit_colors.append(color)
        word = tuple(new)
    return word, tuple(exit_colors)


def words_at_cut(lag):
    """Top-row window distribution from the uniform canonical address."""
    for depth in range(1, 16):
        phase_space = list(itertools.product((1, 2), repeat=depth))
        if min(len(expand((2,), p)[0]) for p in phase_space) > lag:
            break
    else:
        raise ValueError("lag too large for the literal cross-check")
    denominator = 2 * 3**depth
    windows = Counter()
    for phases in phase_space:
        for seed in (1, 2):
            first, outgoing = expand((seed,), phases)
            neighbor, _ = expand((2,), outgoing)
            extended = first + neighbor[:-1]
            for j in range(len(first)):
                windows[extended[j:j+lag+1]] += BASE // denominator
    assert sum(windows.values()) == BASE
    assert all(len(w) == lag + 1 for w in windows)
    return windows


def literal(lag, height):
    windows = words_at_cut(lag)
    phase_space = list(itertools.product((1, 2), repeat=height))
    equal = support = max_fixed = cut = first = physical = marked_first = 0
    for word, weight in windows.items():
        if word[0] != word[-1]:
            continue
        equal += 1
        count = 0
        for p in phase_space:
            if expand(word[:-1], p)[1] != p:
                continue
            count += 1
            length = len(expand(word[:1], p)[0])
            cut += weight
            physical += weight * length
            if all(word[j] != word[0] or expand(word[:j], p)[1] != p for j in range(1, lag)):
                first += weight
                marked_first += weight * length
        support += bool(count)
        max_fixed = max(max_fixed, count)
    return dict(lag=lag, h=height, words=len(windows), equal_ends=equal, support=support,
                max_fixed=max_fixed, cut_den=BASE * 2**height, cut_return=cut, cut_first=first,
                physical_den=BASE * 3**height, physical_return=physical, physical_first=marked_first)


def read_table(path):
    rows = {}
    with path.open() as f:
        for r in csv.DictReader(f):
            x = {field: int(value) for field, value in r.items()}
            k = (x["lag"], x["h"])
            assert k not in rows
            rows[k] = x
    return rows


def check(rows, direct, height):
    last, top = max(rows)
    assert last % 2 == 0 and len(rows) == last // 2 * top
    assert 2 <= last <= 1024 and 1 <= top <= 24
    cut_cumulative, site_cumulative = Counter(), Counter()
    totals = {}
    checked = 0
    for d in range(2, last + 1, 2):
        base = rows[d, 1]
        assert base["words"] > base["equal_ends"] > 0
        assert base["support"] == base["equal_ends"] and base["max_fixed"] == 2
        for h in range(1, top + 1):
            r = rows[d, h]
            assert r["words"] == base["words"] and r["equal_ends"] == base["equal_ends"]
            assert r["cut_den"] == BASE << h and r["physical_den"] == BASE * 3**h
            assert 0 <= r["support"] <= r["equal_ends"]
            assert 0 <= r["max_fixed"] <= 2**h
            assert r["max_fixed"] % 2 == 0
            assert bool(r["support"]) == bool(r["max_fixed"]) == bool(r["cut_return"])
            for tag in ("first", "return"):
                u, v = r["cut_" + tag], r["physical_" + tag]
                assert 0 <= u <= v <= u * 2**h and u % 2 == v % 2 == 0
            assert r["cut_first"] <= r["cut_return"] <= r["cut_den"]
            assert r["physical_first"] <= r["physical_return"] <= r["physical_den"]
            cut_cumulative[h] += r["cut_first"]
            site_cumulative[h] += r["physical_first"]
            assert cut_cumulative[h] <= r["cut_den"] and site_cumulative[h] <= r["physical_den"]
            if h > 1:
                previous = rows[d, h-1]
                assert r["support"] <= previous["support"]
                assert r["max_fixed"] <= 2 * previous["max_fixed"]
                assert r["cut_return"] <= 2 * previous["cut_return"]
                assert cut_cumulative[h] <= 2 * cut_cumulative[h-1]
            if d <= direct and h <= height:
                expected = literal(d, h)
                assert r == expected, (r, expected)
                checked += 1
            totals[d, h] = (cut_cumulative[h], site_cumulative[h])
    # Archived exact upper list for complementary heights. A return
    # is possible through exactly one level below each such height.
    for d, stop in enumerate((2, 3, 5, 8, 18, 7, 4), start=1):
        if 2*d <= last and stop <= top:
            assert rows[2*d, stop-1]["support"] > 0 and not rows[2*d, stop]["support"]
    print(f"checked {len(rows)} return rows, {checked} literal expansion comparisons")
    return totals


def cutoff(h):
    m = 1
    while m**12 < 2**(5*h):
        m += 1
    return m


def make_summary(rows, totals):
    last, top = max(rows)
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(["h", "min_observed_lag", "max_tested_lag", "cut_den", "physical_den",
                  "cut_first_sum", "physical_first_sum", "cutoff", "cut_through_cutoff",
                  "physical_through_cutoff", "physical_escape_fraction"])
    for h in range(1, top + 1):
        min_d = next((d for d in range(2, last+1, 2) if rows[d, h]["cut_return"]), "")
        c = BASE * 2**h
        p = BASE * 3**h
        m = cutoff(h)
        even = m - m % 2
        if even <= last:
            cut, physical = totals[even, h]
            escape = format((p - physical) / p, ".12f")
        else:
            cut = physical = escape = ""
        out.writerow([h, min_d, last, c, p, *totals[last, h], m, cut, physical, escape])
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data" / "returns.csv")
    parser.add_argument("--summary", type=Path, default=ROOT / "data" / "return_summary.csv")
    parser.add_argument("--direct", type=int, default=12, help="largest lag tested by literal expansion")
    parser.add_argument("--height", type=int, default=7, help="largest height tested by literal expansion")
    parser.add_argument("--write", action="store_true", help="regenerate the summary instead of comparing it")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("run without python -O")
    rows = read_table(args.input)
    values = check(rows, args.direct, args.height)
    s = make_summary(rows, values)
    if args.write:
        args.summary.write_text(s)
    else:
        assert args.summary.read_text() == s
    print("first-return summary verified" if not args.write else "wrote first-return summary")


if __name__ == "__main__":
    main()
