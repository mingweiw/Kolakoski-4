#!/usr/bin/env python3
"""Assemble the table behind repeat_at.py and audit the return formulas."""
import argparse
import gzip
from collections import defaultdict
from itertools import groupby
from pathlib import Path

from early_cuts import Sums
from frontier import STARTS
from repeat_at import Returns, WIDTH, HEADER
from verify_complexity import DATA, rows, compare
from verify_coverage import integers

RAW = "height,key,ordinal,position,width"
SCOPE = "h,first_excluded_start,length_upper,ratio,cap"


def packed(path, label, records, write):
    text = (label+"\n"+"".join(",".join(map(str, r))+"\n" for r in records)).encode("ascii")
    if write:
        with gzip.GzipFile(str(path), "wb", mtime=0) as f:
            f.write(text)
    else:
        assert gzip.decompress(path.read_bytes()) == text


def source(raw, last):
    for h in range(1, last+1):
        seq = list(integers(raw/f"{h}.csv.nearby", RAW))
        assert all(r[0] == h for r in seq)
        yield from seq


def check_positions(batch, h, s, repeated):
    # Independently expand the first WIDTH tiles and check every start.
    start = [s.key(t, h) for t in range(WIDTH+1)]
    assert len(batch) >= WIDTH+1
    _, zero, stop, finish, null = batch[-1]
    assert zero == null == 0 and stop >= WIDTH and finish >= start[-1][1]
    goals = {k//2 for k, _ in start[:-1]}
    keyed, unkeyed = {}, {}
    widths = {}
    prior, left = -1, 0
    for i, (j, k, p, x, w) in enumerate(batch[:-1]):
        assert j == h and 0 <= k < 2**(h+1) and k//2 in goals
        assert prior < p < stop and left <= x and x+w <= finish and w > 0
        assert (p%2 == 0) == bool(k&2)
        if p == prior+1:
            assert x == left
        if i < WIDTH:
            assert p == i and start[i] == (k, x) and start[i+1][1] == x+w
        else:
            assert k not in keyed
            keyed[k] = (p, x)
            unkeyed.setdefault(k//2, (p, x))
        assert w == widths.setdefault(k, w)
        prior, left = p, x+w
    # A different scan at some heights recorded the first 256 phases
    # all the way to 2*3^h. Check every overlapping post-list first hit.
    if h in repeated:
        within = 2*3**h
        first = {}
        for p, k, x in repeated[h]:
            if p >= WIDTH:
                first.setdefault(k, (p, x))
        for k in {q for j, _ in start[:256] for q in (j, j^1)}:
            a = keyed.get(k)
            b = first.get(k)
            if (a and a[1] < within) or (b and b[0] < stop):
                assert a == b, (h, k, a, b)
    return start, keyed, unkeyed


def returned(h, s, start, keyed, unkeyed):
    result = [(h, WIDTH, s.cascade(WIDTH, h, -1), s.cascade(WIDTH, h, 1),
               start[WIDTH][1], 0, 0, 0, 0)]
    # The earliest two events at a given key differ by whether we
    # prescribe the seed. Scan the small list backwards to handle ties.
    for t in range(WIDTH-1, -1, -1):
        k, x = start[t]
        assert k in keyed and k//2 in unkeyed, (h, t, k)
        p, y = keyed[k]
        r, z = unkeyed[k//2]
        assert t < r <= p and x < z <= y
        if h:
            assert (r-t)%2 == (p-t)%2 == 0
        if h and t == 0:
            lo = 0
        else:
            lo = s.cascade(t, h, -1)
        hi = s.cascade(t, h, 1)
        assert lo <= x <= hi
        result.append((h, t, lo, hi, x, p, y-x, r, z-x))
        keyed[k] = unkeyed[k//2] = (t, x)
    return result[::-1]


def assemble(args):
    path = DATA/"near_visits.csv.gz"
    if args.raw:
        assert args.write
        packed(path, RAW, source(args.raw, args.height), True)
    repeated = defaultdict(list)
    for j, p, k, x, w, left, copy in integers(DATA/"early_hits.csv", STARTS):
        repeated[j].append((p, k, x))
    s = Sums()
    s.generate(WIDTH+20)
    base = [s.key(t, 0) for t in range(WIDTH+1)]
    keyed = {}
    for t in range(WIDTH+6, WIDTH-1, -1):
        keyed[s.letters[t]-1] = t, t
    results = returned(0, s, base, keyed, {0: (WIDTH, WIDTH)})
    levels = {int(r["j"]): (int(r["minimum"]), int(r["maximum"]))
              for r in rows(DATA/"strong_levels.csv")}
    scope = [(0, WIDTH, 1, WIDTH-1, 1)]
    for h, batch in groupby(integers(path, RAW), key=lambda r: r[0]):
        assert len(scope) == h
        start, keyed, unkeyed = check_positions(list(batch), h, s, repeated)
        row = returned(h, s, start, keyed, unkeyed)
        results.extend(row)
        limit = levels[h-1][0]+1
        max_size = min(limit, levels[h][1]) if h in levels else limit
        # The last column is the cutoff if the search stops at h.
        # Lower levels must use the maximum for their entire generation.
        if h > 1:
            j, a, _, _, cap = scope[-1]
            m = levels[j][1]
            scope[-1] = j, a, m, (a-1)//m, cap
        threshold = row[-1][2]
        scope.append((h, threshold, max_size, (threshold-1)//max_size, limit))
    assert len(scope) >= 14
    packed(DATA/"near_returns.csv.gz", HEADER, results, args.write)
    compare(DATA/"near_scope.csv", SCOPE, scope, args.write)
    return s


def test(s, size, last):
    table = Returns()
    v = bytes(s.letters[:size])
    if len(v) < size:
        s.generate(size)
        v = bytes(s.letters[:size])
    visits = 0
    for name, seq in (("W", v), ("K", b"\1"+v)):
        for n in range(1, last+1):
            for a in range(min(200, table.ratio*n)+1):
                m = seq.find(seq[a:a+n], a+1)
                d = table.query(a, n, name).shift
                assert (m == a+d) if m != -1 else (a+d+n > len(seq))
                visits += 1
    # Large lengths sample both sides of terminal transitions at the
    # origin and at the first suffix, using the separately assembled lists.
    for name, path, a, col in (("W", "prefix_repeats.csv", 0, "return_distance"),
                               ("W", "suffix_returns.csv", 1, "return_lower")):
        for r in rows(DATA/path):
            if r.get("exact", "1") == "0":
                continue
            lower = int(r.get("W_from", r.get("from_length")))
            upper = int(r.get("W_through", r.get("through_length")))
            for n in {lower, min(upper, table.cap)}:
                if lower <= n <= table.cap:
                    assert table.query(a, n, name).shift == int(r[col])
    print(f"{visits} raw searches agreed. Length <= {table.cap:,}, start <= {table.ratio} times length.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path)
    cli.add_argument("--height", type=int, default=31)
    cli.add_argument("--size", type=int, default=1000000)
    cli.add_argument("--direct", type=int, default=25)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    test(assemble(args), args.size, args.direct)
