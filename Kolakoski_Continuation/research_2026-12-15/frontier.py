#!/usr/bin/env python3
"""Check the sharp left extension threshold and its classical witnesses."""
import argparse
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

from early_cuts import Sums
from prefix_repeats import proof
from suffix_repeats import RAW as SECOND
from verify_complexity import DATA, compare, rows
from verify_coverage import direct_words, identify, integers
from verify_observations import word_and_integral

HEAD = "height,ordinal,position,width,left"
STARTS = "height,ordinal,key,position,width,left,copy"
RESULT = ("h,from_start,through_start,critical_end,length,key,preceding,exact,"
          "first_ordinal_lower,first_shift_lower")


def assemble(raw, height, s):
    for h in range(13, height+1):
        if h <= 31:
            yield from integers(raw/f"{h}.csv.frontier", HEAD)
        else:
            key, _ = s.key(2, h)
            for j, p, k, x, l, left, _ in integers(DATA/"early_hits.csv", STARTS):
                if j == h and k == key and p > 2:
                    yield h, p, x, l, left
            # Only the starting position is required to lie inside the prefix.
            g, = (r for r in rows(DATA/"global.csv") if int(r["N"]) == h)
            n = int(g["complete_driver"])+bool(int(g["tail"]))
            yield h, n, int(g["sites"]), 0, 0


def group(file, header):
    result = defaultdict(list)
    for j, *row in integers(DATA/file, header):
        result[j].append(tuple(row))
    return result


def preceding(s, j):
    """First excluded endpoint for ambiguity in the immediate predecessor."""
    x = j
    steps = 0
    while s.letters[x] != s.letters[x+1]:
        u, v = 2, x
        while u < v:
            mid = (u+v)//2
            if s(mid) < x+1:
                u = mid+1
            else:
                v = mid
        assert s(u) == x+1 and u < x
        steps += 1
        x = u
    return s.cascade(x+1, steps, 1)+1


def exhaustive(s, limit):
    # Test both forms of forcing against *all* allowed smooth contexts.
    total = 0
    w = bytes(s.letters[:limit+2])
    for size, level in enumerate(direct_words(limit), 1):
        y = size+1
        target = w[1:y]
        assert target in level
        first = y
        for v in level:
            if v == target:
                continue
            j = y-1
            while v[j-1] == w[j]:
                j -= 1
            first = min(first, j+1)
        for a in range(2, y):
            assert (a < first) == (y >= s.force(a))
            total += 1
        for j in range(2, limit+2-size):
            alt = bytes([3-w[j-1]])+w[j:j+size-1]
            assert (alt in level) == (j+size-1 < preceding(s, j))
            total += 1
    print(f"All smooth left contexts through {limit} digits passed {total} checks.")


def direct(s, h, c, r, cut):
    # Literal first occurrence of the critical block with the other past.
    b = bytes(s.letters)
    opposite = bytes([3-b[c-1]])+b[c:r]
    i = b.find(opposite, c)
    assert i >= c and b[i+len(opposite)] != b[r]
    z = i-(c-1)
    u, v = 3, 4
    while s.cascade(v, h) < cut+z:
        v *= 2
    while u < v:
        mid = (u+v)//2
        if s.cascade(mid, h) < cut+z:
            u = mid+1
        else:
            v = mid
    assert s.key(u, h) == (s.key(2, h)[0], cut+z)
    assert b[u-1] == 1
    return u, z


def check(s, h, hits, suffix, previous):
    cut = s.cascade(2, h)
    width = s.cascade(3, h)-cut
    stop, finish, zero, last = hits[-1]
    assert stop > 2 and finish > cut and zero == last == 0
    cur = {}
    for p, x, w, left in hits[:-1]:
        assert p > 2 and p < stop and p%2 == 0 and left in (1, 2)
        assert width == w and cut < x < finish and p not in cur
        cur[p] = (x, left)
    assert sorted(cur) == list(cur) and sorted(cur.values()) == list(cur.values())
    if h <= 31:
        # The matches with preceding 2 were also recorded one tile earlier.
        assert suffix[-1] == (stop, finish, 0, 0, 0, 0, 0)
        neighbours = {p+1: x+w for p, x, w, seed, _, _, match in suffix[:-1]
                      if seed == 2 and match >= 2 and p+1 < stop}
        assert neighbours == {p: x for p, (x, left) in cur.items() if left == 2}
    if previous:
        # Dropping the bottom phase bit preserves the driver index and left digit.
        smaller = {p: left for p, _, _, left in previous[:-1]}
        for p, (_, left) in cur.items():
            if p < previous[-1][0]:
                assert smaller[p] == left
    for p, (x, left) in cur.items():
        if left == 1:
            return 1, p, x-cut
    return 0, stop, finish-cut


def run(args):
    s = Sums()
    s.generate(7_000_000)
    w, val = word_and_integral(500000)
    assert w == s.letters[:len(w)]
    assert all(val[i] == s(i) for i in range(0, len(val), 11))
    if args.raw:
        assert args.write and 13 <= args.height <= 33
        compare(DATA/"frontier_hits.csv", HEAD, assemble(args.raw, args.height, s), True)
    source = group("frontier_hits.csv", HEAD)
    upper = max(source)
    assert sorted(source) == list(range(13, upper+1))
    suffix = group("suffix_hits.csv", SECOND)
    c, r = s.thresholds(upper+1)
    proof(DATA, [])
    small_c, small_r = s.thresholds(36)
    assert small_c[10] >= small_r[6]+6 and small_c[-1] >= 2*3**11
    assert 15001**4 < 50640*10000**3
    assert all(y*10000 < 50640*x for x, y in zip(small_c, small_r))
    out = []
    lower = 0
    for h in range(upper+1):
        a, b, y = c[h], c[h+1]-1, r[h]
        assert a <= b < y and s.force(a) == s.force(b) == y+1
        key, cut = s.key(2, h)
        block = bytes(s.letters[a:y])
        assert identify(block) == (h, key, 1, cut-a)
        assert preceding(s, a) == y+1
        if h <= 13:
            literal = direct(s, h, a, y, cut)
        if h < 13:
            exact, p, z = 1, *literal
        else:
            exact, p, z = check(s, h, source[h], suffix[h], source.get(h-1))
            if h == 13:
                assert exact and (p, z) == literal
        if exact:
            assert lower <= p
        lower = max(lower, p)
        out.append((h, a, b, y, y-a, key, s.letters[a-1], exact, p, z))
    compare(DATA/"frontier.csv", RESULT, out, args.write)
    # Also check a substantially longer run of immediate-predecessor thresholds.
    longest = 0
    for j in range(2, min(args.starts, c[-1]-1)+1):
        i = bisect_right(c, j)-1
        assert i <= upper
        last = preceding(s, j)-1
        longest = max(longest, last)
        assert longest == r[i] and (last == r[i]) == (j == c[i])
    exhaustive(s, args.exhaustive)
    certified = max(j for j, *_, exact, p, z in out if exact)
    print(f"Latest witnessed height {certified}, sharp for starts through {c[certified+1]-1:,}.")
    if args.start is not None:
        end = s.force(args.start)
        print(f"Start {args.start}, forced at exclusive endpoint {end}, length {end-args.start}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path)
    cli.add_argument("--height", type=int, default=33)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--starts", type=int, default=1000)
    cli.add_argument("--exhaustive", type=int, default=18)
    cli.add_argument("--start", type=int)
    run(cli.parse_args())
