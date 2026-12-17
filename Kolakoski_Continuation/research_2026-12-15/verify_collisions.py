#!/usr/bin/env python3
"""Check the entire first-repetition function in a fixed Kolakoski prefix."""
import argparse
import gzip
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple

from early_cuts import Sums
from first_repeat import Repetitions, COLUMNS, Record
from repeat_at import Returns
from verify_complexity import DATA, rows, compare
from verify_coverage import integers

PAIRS = "h,t,p,key,later,cut,second,left,gap,letter"
SPANS = "h,count,last_ordinal,last_key,last_cut,duplicates,first_p"
CHECKS = "base,h,scanned_all,length_upper,W_finish,K_finish,excluded_after"


class Witness(NamedTuple):
    second: int
    a: int
    length: int
    h: int
    t: int
    p: int


def maxima(depth):
    """Every word with terminal height h fits a padded pair at generation h."""
    m = [int(r["maximum"]) for r in rows(DATA/"strong_levels.csv")]
    assert len(m) >= 31
    cert, = (r for r in rows(DATA/"slope_summary.csv") if int(r["h"]) == 28)
    assert int(cert["q"]) == 8192 and int(cert["interval_error_xq"]) == 25151710
    while len(m) <= depth:
        m.append(((3*8192+1)*m[-1]+25151710)//16384+2)
    return m


def literal_pairs(s, h, end, count, entries, factor=24):
    """Regenerate all phase matches, widths, offsets and margins at a small height."""
    seen = defaultdict(list)
    for i in range(count):
        k, x = s.key(i, h)
        assert x < end
        seen[k//2].append((i, k, x))
    assert count == (factor << (h//2)) or s.cascade(count, h) >= end
    result = []
    for phase, hits in sorted(seen.items()):
        for j, (p, key, y) in enumerate(hits):
            left = y-s.cascade(p, h, -1) if p else 0
            gap = s.cascade(p, h, 1)-y
            reach = s.cascade(p+1, h, 1)-y
            for t, a, x in hits[:j]:
                assert phase == a//2 == key//2
                if t:
                    assert left == x-s.cascade(t, h, -1)
                assert gap == s.cascade(t, h, 1)-x
                if key == a:
                    assert reach == s.cascade(t+1, h, 1)-x
                result.append((h, t, p, a, key, x, y, left, gap, reach if key == a else 0))
    assert entries == result


def witnesses(pairs, spans, base, literal, factor=24):
    end = 2*3**base
    s = Sums()
    s.generate(64)
    candidates = defaultdict(list)
    # The only cases with no derivative step and K's initial 12.
    for name, w in (("W", bytes(s.letters)), ("K", b"\1"+s.letters)):
        for n in (1, 2):
            seen = {}
            for p in range(len(w)-n+1):
                part = w[p:p+n]
                if part in seen:
                    candidates[name].append(Witness(p, seen[part], n, 0, -1, -1))
                    break
                seen[part] = p
    groups = defaultdict(list)
    for row in pairs:
        groups[row[0]].append(row)
    listed = Returns()
    assert 0 <= literal <= min(16, max(r[0] for r in spans))
    for h, count, j, last_key, last_x, copies, first in spans:
        assert h >= 1 and 1 <= count <= factor << (h//2) and j == count-1
        assert 0 <= last_key < 2**(h+1) and last_x < end
        assert bool(last_key&2) == (j%2 == 0)
        entries = groups.pop(h, [])
        assert len(entries) == copies and min((e[2] for e in entries), default=count) == first
        if h <= literal:
            assert s.key(j, h) == (last_key, last_x)
            literal_pairs(s, h, end, count, entries, factor)
        events, prior = {}, None
        for _, t, p, key, k, x, y, left, gap, letter in entries:
            order = (key//2, p, t)
            assert prior is None or prior < order
            prior = order
            assert 0 <= key < 2**(h+1) and key//2 == k//2
            assert 0 <= t < p < count and t%2 == p%2 and bool(k&2) == (t%2 == 0)
            assert 0 <= x < y <= last_x and (x == 0) == (t == 0)
            assert (t == 0 or left < x) and 0 < left < y and gap >= 1
            assert (letter>gap if key == k else letter == 0)
            for index, state, pos in ((t, key, x), (p, k, y)):
                assert events.setdefault(index, (state, pos)) == (state, pos)
            if t < 1024 and h < len(listed.levels):
                u, v, r = listed.levels[h]
                assert x == r[t][0] and (not t or x-left == u[t]) and x+gap == v[t]
                assert r[t][3] <= p and r[t][4] <= y-x
                if letter:
                    assert x+letter == v[t+1] and r[t][1] <= p and r[t][2] <= y-x
            if t:
                n = left+max(letter, gap)
                candidates["W"].append(Witness(y-left, x-left, n, h, t, p))
                candidates["K"].append(Witness(y-left+1, x-left+1, n, h, t, p))
            elif letter:
                assert key == 2**(h+1)-1 and letter >= 2
                candidates["W"].append(Witness(y, 0, letter, h, t, p))
                candidates["K"].append(Witness(y, 0, letter+1, h, t, p))
        locations = [events[i][1] for i in sorted(events)]
        assert all(a < b for a, b in zip(locations, locations[1:]))
    assert not groups
    return candidates


def envelope(candidates, end):
    top, out = 0, []
    for b, a, n, h, t, p in sorted(candidates):
        assert a < b
        n = min(n, end-b)
        if n <= top:
            continue
        if out and out[-1].second == b:
            # Keep the longer witness over the whole plateau.
            start = out.pop().first
        else:
            start = top+1
        out.append(Record(start, n, a, b, h, t, p))
        top = n
    assert top and out[0].first == 1
    for i, r in enumerate(out):
        assert r.first <= r.last and r.second+r.last <= end
        if i:
            assert out[i-1].last+1 == r.first and out[i-1].second < r.second
    return out


def certify(results, spans, base):
    # A terminal cut is strictly before the end of the copy. Later
    # unreported cuts at a truncated level cannot give an earlier answer.
    depth = len(spans)
    assert [r[0] for r in spans] == list(range(1, depth+1))
    assert spans[-1][1] < 24 << (depth//2) and spans[-1][-2] == 0
    bounds = maxima(depth)
    output = []
    for h, count, _, _, x, *_ in spans:
        cap = 24 << (h//2)
        complete = int(count < cap)
        largest = bounds[h]
        finish = []
        if not complete:
            for letter in ("W", "K"):
                n = largest+int(letter == "K")
                lines = results[letter]
                i = bisect_left([r.last for r in lines], n)
                assert i < len(lines), (h, letter, n)
                value = lines[i].second+n
                assert value <= x+1, (h, letter, value, x+1)
                finish.append(value)
        else:
            finish = ["", ""]
        output.append((base, h, complete, largest, *finish, x+1 if not complete else ""))
    return output


def raw_words(results, through):
    if not through:
        return
    N = max(next(r.second for r in seq if through <= r.last)
            for seq in results.values())+through
    s = Sums()
    s.generate(N)
    w = bytes(s.letters)
    for name, text in (("W", w), ("K", b"\1"+w)):
        entries = results[name]
        for n in range(1, through+1):
            r = next(r for r in entries if n <= r.last)
            a, b = r.original, r.second
            assert text[a:a+n] == text[b:b+n]
            assert len({text[i:i+n] for i in range(b)}) == b
    print(f"First duplicate checked in literal W and K for lengths 1..{through}.")


def restored(h, key, size):
    """Literal integration with both flanks, from a singleton or a gap."""
    word = bytearray([1+(key&1)] if size else [])
    left = 0
    for j in range(1, h+1):
        c = 1+(((key >> j)&1) ^ (left&1))
        left = 1+sum(word[:left])
        a = bytearray([3-c])
        for n in word:
            a.append(c)
            if n == 2:
                a.append(c)
            c = 3-c
        a.append(c)
        word = a
    return left, bytes(word).translate(bytes.maketrans(b"\1\2", b"12"))


def million(pairs, results, directory):
    # At D_21 the top two lists are short enough to check by summing
    # literal digits. The height-29 maximum excludes every lesser level.
    end = 2*3**21
    targets = {h: [r for r in pairs if r[0] == h and r[6] < end] for h in (30, 31)}
    assert maxima(29)[29] == 848359 and not targets[31] and len(targets[30]) == 2
    samples = []
    for h, t, p, key, other, x, y, left, gap, reach in targets[30]:
        u, w = restored(h, key, 0)
        assert u == left and len(w) == left+gap
        if key == other:
            v, w = restored(h, key, 1)
            assert v == left and len(w) == left+reach
        samples.append((len(w), x-left, y-left, w))
    samples.sort()
    assert samples[0][0] < 1000000
    length, a, b, w = samples[1]
    assert (length, a, b) == (1079965, 307998676, 9364630211)
    assert gzip.decompress((DATA/"repeated_million.txt.gz").read_bytes()) == w[:1000000]
    for name, delta in (("W", 0), ("K", 1)):
        r = next(r for r in results[name] if r.last >= 1000000)
        assert (r.original, r.second, r.last) == (a+delta, b+delta, length)
    if not directory:
        return
    assert (directory/"exact.txt").read_bytes() == w
    for h in (30, 31):
        seen = defaultdict(list)
        found = []
        stop = 0
        path = directory/f"literal{h}.csv"
        for j, key, p, x, width in integers(path, "height,key,ordinal,position,width"):
            assert j == h
            if x >= end:
                break
            assert x == stop and width > 0
            for t, k, y in seen[key//2]:
                found.append((h, t, p, k, key, y, x))
            seen[key//2].append((p, key, x))
            stop += width
        assert stop >= end
        assert sorted(found) == sorted(r[:7] for r in targets[h])
        print(f"Literal digit sums give {len(found)} pairs at h={h} in D_21.")


def run(args):
    if args.raw:
        a, b = args.raw
        base = args.base
    else:
        a, b = DATA/"initial_pairs.csv", DATA/"pair_spans.csv"
        base = int(next(rows(DATA/"collision_checks.csv"))["base"])
    pairs = list(integers(a, PAIRS))
    spans = list(integers(b, SPANS))
    c = witnesses(pairs, spans, base, args.literal)
    results = {name: envelope(c[name], 2*3**base) for name in ("W", "K")}
    checks = certify(results, spans, base)
    raw_words(results, args.direct)
    if base >= 21:
        million(pairs, results, args.columns)
    records = []
    for word, entries in results.items():
        records.extend((word, *r) for r in entries)
        r = entries[-1]
        print(f"{word} in 2*3^{base}: longest repeat {r.last:,} at {r.original:,}, "
              f"{r.second:,}. {len(entries)} plateaus.")
    if args.raw and not args.write:
        return
    compare(DATA/"initial_pairs.csv", PAIRS, pairs, args.write)
    compare(DATA/"pair_spans.csv", SPANS, spans, args.write)
    compare(DATA/"collision_checks.csv", CHECKS, checks, args.write)
    compare(DATA/"first_collisions.csv", COLUMNS, records, args.write)
    for name, entries in results.items():
        query = Repetitions(name)
        assert query.table == entries
        for r in entries:
            for n in {r.first, r.last}:
                assert query.query(n) == r
                assert query.longest(r.second+n) == n
                assert query.longest(r.second+n-1) == n-1
        assert query.longest(query.limit) == entries[-1].last


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, nargs=2, metavar=("PAIRS", "SPANS"))
    parser.add_argument("--base", type=int, default=33)
    parser.add_argument("--direct", type=int, default=150)
    parser.add_argument("--literal", type=int, default=10)
    parser.add_argument("--columns", type=Path, help="additional literal h=30 and h=31 replays")
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args())
