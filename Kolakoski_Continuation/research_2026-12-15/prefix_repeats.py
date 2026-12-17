#!/usr/bin/env python3
"""First returns of the entire initial word and bounds covering every later length."""
import argparse
from bisect import bisect_left
from fractions import Fraction
from itertools import groupby
from pathlib import Path

import lookup
from verify_complexity import DATA, compare, rows
from verify_coverage import integers
from verify_observations import word_and_integral

HEAD = "height,W_from,W_through,ordinal,return_distance,first_tile_length"
MORE = "height,ordinal,position,width,agreement"
TAIL = "height,W_from,W_through,return_lower,exact,scan_height"
BOUND = "height,from_length,steps,return_ratio_lower,proof_end,observed_return"
MINIMA = "word,from_length,exact,lower_numerator,lower_denominator,attained_length"
EXCEPT = "from_length,through_length,K_return,initial_saving,subsequent_saving"


def seed_info(last):
    limit = 2**12
    while True:
        w, s = word_and_integral(limit)
        p = 2
        result = [(0, 1, 1, 1)]
        for h in range(1, last+1):
            if p >= len(s):
                break
            b, p = p, s[p]+(w[p-1] == 1)
            result.append((h, b, p-1, s[result[-1][3]]))
        if len(result) > last:
            return result[1:]
        limit *= 2


def assemble(raw, info, data, scans):
    table = []
    w, s = word_and_integral(10000)
    w = bytes(w)
    for h, a, b, width in info:
        if h < 5:
            distance = w.find(w[:a], 1)
            assert distance > 0
            p = distance
            for _ in range(h):
                k = bisect_left(s, p)
                assert s[k] == p and k % 2 == 0
                p = k
            assert w[p] == 2
        else:
            ((j, p, distance, length, scan),) = integers(raw/f"{h}.csv",
                                                        "height,ordinal,position,width,scanned")
            assert j == h and width == length and 0 < p < scan, (h, p, distance)
        table.append((h, a, b, p, distance, width))
    compare(data/"prefix_repeats.csv", HEAD, table, True)
    hits = []
    for h in range(13, scans+1):
        hits.extend(integers(raw/f"{h}.csv.prefix", MORE))
    compare(data/"repeat_hits.csv", MORE, hits, True)


def extended(data, base, write):
    """Test every overlap of independent prefix-return lists. Then extend the table."""
    path = data/"repeat_hits.csv"
    scans = {h: list(g) for h, g in groupby(integers(path, MORE), lambda r: r[0])}
    assert sorted(scans) == list(range(13, 13+len(scans))) and len(scans)+12 <= len(base)
    ends = {int(r["height"]): (int(r["driver_read"]), int(r["sites_read"]))
            for r in rows(data/"appearance_summary.csv")}
    assert set(scans) <= ends.keys()
    top_c = max((r[-1] for g in scans.values() for r in g), default=0)
    count = 12
    info = seed_info(count)
    while info[-1][2] < top_c:
        count += 5
        info = seed_info(count)
    levels = {1: 0, **{b: h for h, _, b, _ in info}}
    # An agreement of length b_{j+1}-1 at the driver adds j levels.
    observed = {}
    lower = {}
    for h, rows_at_h in scans.items():
        _, _, _, p, z, width = base[h-1]
        assert rows_at_h[0][1:4] == (p, z, width)
        assert rows_at_h[-1] == (h, *ends[h], 0, 0)
        assert all(i[1] < j[1] and i[2]+width <= j[2]
                   for i, j in zip(rows_at_h, rows_at_h[1:]))
        hits = []
        for _, p, z, l, c in rows_at_h[:-1]:
            assert p % 2 == 0 and p >= 4 and l == width and c in levels
            hits.append((z, h+levels[c]))
        end = rows_at_h[-1][2]
        for j in range(h, 2+max(t for _, t in hits)):
            part = [(x, k) for x, k in hits if k >= j]
            if part:
                if j in observed:
                    prior, stop, _ = observed[j]
                    both = min(stop, end)
                    assert [r for r in prior if r[0] < both] == [r for r in part if r[0] < both]
                if j not in observed or observed[j][1] < end:
                    observed[j] = (part, end, h)
                if j <= len(base):
                    assert base[j-1][4] == part[0][0]
            else:
                lower[j] = max(lower.get(j, (0, 0)), (end, h))
    for h, (floor, _) in lower.items():
        if h in observed:
            assert observed[h][0][0][0] >= floor
        if h <= len(base):
            assert base[h-1][4] >= floor
    top = max([len(base), *observed.keys()])
    stop = top+int(top+1 in lower)
    out = list(base)
    tail = []
    for h, a, b, width in seed_info(stop)[len(base):]:
        if h <= top:
            seq, _, key = observed[h]
            z = seq[0][0]
        else:
            z, key = lower[h]
        tail.append((h, a, b, z, int(h <= top), key))
        out.append((h, a, b, 0, z, width))
    compare(data/"repeat_tail.csv", TAIL, tail, write)
    if scans:
        print(f"Cross-checked {sum(len(g)-1 for g in scans.values())} repeats "
              f"at {len(scans)} heights. Extended by {top-len(base)} heights.")
    return out[:top], out


def literal(table, depth):
    assert 1 <= depth <= len(table)
    *_, end, _, z, _ = table[depth-1]
    w, s = word_and_integral(end+z+8)
    w = bytes(w)
    k = b"\1"+w
    assert [k.find(k[:n], 1) for n in (1, 2)] == [3, 4]
    assert w.find(w[:1], 1) == 1
    for h, a, b, p, r, width in table[:depth]:
        for n in (a, b):
            assert w.find(w[:n], 1) == r
            assert k.find(k[:n+1], 1) == r
        t = p
        for _ in range(h):
            assert t % 2 == 0 and w[t] == 2
            t = s[t]
        assert t == r and w[:width] == w[r:r+width]
    print(f"Direct prefix search through h={depth}, both ends of each interval")


def proof(data, table):
    """Prove a <= S(x)/x <= b for x >= D_11 and retain exact S below it."""
    cutoff = 2*3**11
    start, end = 0, 0
    for r in rows(data/"prefix.csv"):
        if int(r["N"]) == 11:
            assert int(r["end"]) == cutoff and 5000*abs(int(r["end_sum"])) <= cutoff
        if int(r["N"]) <= 11:
            continue
        if not start:
            start = int(r["end"])//3
        else:
            assert int(r["end"]) == 3*end
        end = int(r["end"])
        assert 5000*int(r["min_ratio_sum"]) >= -int(r["min_ratio_at"])
        assert 5000*int(r["max_ratio_sum"]) <= int(r["max_ratio_at"])
    assert start == cutoff
    charge = next(r for r in rows(data/"slope_summary.csv") if int(r["h"]) == 28)
    assert 5000*(end+int(charge["interval_error_xq"])) <= end*int(charge["q"])
    _, s = word_and_integral(2*cutoff)
    assert len(s) > cutoff
    assert 5000*abs(2*s[cutoff]-3*cutoff) <= cutoff
    result = []
    for h, _, b, _, distance, _ in table:
        x = b+1+3
        if x > distance:
            continue
        k = 0
        while True:
            y = s[x] if x < cutoff else 15001*x//10000
            if y > distance:
                break
            x, k = y, k+1
        assert 0 < x <= distance
        # For all n>=cutoff this makes R(n)/n >= (1.4999)^k.
        lower = (14999**k)//(10000**k)
        result.append((h, max(table[h-1][1]+1, cutoff), k, lower, x, distance))
    return result


def changes(table, name):
    if name == "W":
        yield 1, 1, 1
    else:
        yield 1, 1, 3
        yield 2, 2, 4
    shift = int(name == "K")
    for _, a, b, _, r, _ in table:
        yield a+shift, b+shift, r


def lower_limits(table, best):
    answer = []
    for name in "WK":
        finite = list(changes(table, name))
        first = best[1]-int(name == "W" and best[1] > 2*3**11)
        if finite[-1][1]+1 < first:
            continue
        checkpoints = {1, 2, 3, 10, 100, 10**3, 10**4, 10**5, 10**6}
        checkpoints.update(row[0] for row in finite)
        for a in sorted(checkpoints):
            if a > finite[-1][1]:
                continue
            m, n = min((Fraction(r, b), b) for _, b, r in finite if b >= a)
            exact = int(m <= best[3])
            if not exact:
                m, n = Fraction(best[3]), 0
            answer.append((name, a, exact, m.numerator, m.denominator, n))
    return answer


def covering(data, table):
    parts = lookup.read(data/"appearance.csv")
    cap = min(parts["W"][-1].last, table[-1][2]+1)
    points = {1, cap+1}
    for entries in parts.values():
        points.update(e.first for e in entries if e.first <= cap)
    points.update(a for a, _, _ in changes(table, "K") if a <= cap)
    points.update(e.first+1 for e in parts["W"] if e.first < cap)
    seq = sorted(points)
    for a, b in zip(seq, seq[1:]):
        # The three functions are constant throughout [a,b) after
        # subtracting the queried length from T. Test the common partition.
        w, k = (lookup.entry(parts[name], a).start for name in "WK")
        gap = next(r for x, y, r in changes(table, "K") if x <= a <= y)
        assert w+1 == max(k, gap) and k != gap
        if a >= 2:
            assert lookup.entry(parts["W"], a-1).start <= k
        assert a < b
    unusual = []
    for e in parts["W"]:
        a, b = e.first, min(e.last, cap)
        if a > b:
            break
        k0 = lookup.entry(parts["K"], a).start
        k1 = lookup.entry(parts["K"], b).start
        if k0 == e.start+1:
            assert k1 == k0
            continue
        assert k1 <= e.start and (a == b or k1 == e.start)
        unusual.append((a, b, e.start+1, e.start+1-k0, int(b > a)))
    print(f"Both covering conventions cross-checked through {cap:,}")
    return unusual


def run(args):
    path = args.data/"prefix_repeats.csv"
    if args.raw:
        assert args.write
        assemble(args.raw, seed_info(args.height), args.data, args.scans or args.height)
    table = list(integers(path, HEAD))
    last = 0
    old = 0
    for row, (j, start, end, l) in zip(table, seed_info(len(table)), strict=True):
        h, a, b, p, z, width = row
        assert (h, a, b, width) == (j, start, end, l)
        assert 4 <= p <= z and p >= last and p % 2 == 0
        if last:
            assert (p == last) == (old % 2 == 0)
            assert z >= 4*old//3
        last, old = p, z
    if args.direct:
        literal(table, min(args.direct, len(table)))
    table, bounds = extended(args.data, table, args.write)
    cert = proof(args.data, bounds)
    best = max(cert, key=lambda t: t[3])
    compare(args.data/"repeat_bounds.csv", BOUND, cert, args.write)
    compare(args.data/"repeat_minima.csv", MINIMA, lower_limits(table, best), args.write)
    compare(args.data/"repeat_exceptions.csv", EXCEPT, covering(args.data, table), args.write)
    print(f"W has exact first positive returns through length {table[-1][2]:,}, "
          f"K through {table[-1][2]+1:,}")
    print(f"For both words, all n >= {best[1]:,} have return distance >= {best[3]:,} n")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--direct", type=int, default=11)
    p.add_argument("--raw", type=Path)
    p.add_argument("--height", type=int, default=31)
    p.add_argument("--scans", type=int, help="last simultaneous list in the raw files")
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
