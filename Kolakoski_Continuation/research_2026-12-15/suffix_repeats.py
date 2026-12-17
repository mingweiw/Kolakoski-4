#!/usr/bin/env python3
"""Verify simultaneous prefix returns of W[1:] and all sufficiently early shifts."""
import argparse
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

from prefix_repeats import HEAD, MORE, proof
from verify_complexity import DATA, compare, rows
from verify_coverage import integers
from verify_observations import word_and_integral

RAW = "height,ordinal,position,width,seed,left,outer,agreement"
RECORD = ("height,threshold,from_length,through_length,exact,return_lower,"
          "outer,left,agreement,scan_height")
PROOF = "height,threshold,from_length,steps,return_ratio_lower,proof_end,observed_return"


def clocks(limit):
    # Index 2h is a_h, index 2h-1 is d_h. The last item is a spare endpoint.
    n = max(3*2*3**11, 4096)
    while True:
        w, s = word_and_integral(n)
        a = [1, 2]
        left = [1]
        while len(a) <= limit:
            if max(a[-2], left[-1]+1) >= len(s):
                break
            a.append(s[a[-2]]+1)
            if len(a) % 2 == 1:
                left.append(s[left[-1]+1]-2)
        if len(a) > limit:
            break
        n *= 2
    # Compare the advances of both endpoints of the retained derivative.
    assert all(x < y for x, y in zip(a, a[1:]))
    assert left[10]+1 >= a[14]+6
    for j in range(len(left)-4):
        assert a[2*j+2] <= 6*left[j]
        assert left[j+3]+1 >= a[2*j]
    assert left[-5] >= 1000
    assert all(20*(s[i+1]-2) <= 31*i for i in range(1000, 2*3**11))
    assert 31**4 < 6*20**4
    return a, left, s


def check_raw(data, height, a, s):
    starts = {}
    q = defaultdict(list)
    for h, entry, pos, width, c in integers(data/"repeat_hits.csv", MORE):
        q[h].append((entry, pos, width, c))
    top = {h: length for h, _, _, _, _, length in integers(data/"prefix_repeats.csv", HEAD)}
    batches = defaultdict(list)
    for row in integers(data/"suffix_hits.csv", RAW):
        batches[row[0]].append(row[1:])
    assert sorted(batches) == list(range(13, height+1))
    past, past_end = [], 0
    for h, group in batches.items():
        # Ignore the sentinel in the list of positive visits.
        stop, finish, *terminal = group[-1]
        assert not any(terminal) and q[h][-1] == (stop, finish, 0, 0)
        expected = {p+1: (x+width, c-1) for p, x, width, c in q[h][:-1] if p+1 < stop}
        hits = []
        old = 1
        end = finish-top[h]
        for p, z, length, seed, first, second, c in group[:-1]:
            assert p % 2 == 1 and old < p < stop
            assert seed in (1, 2) and (seed == 1) == (c == 0)
            assert first in (1, 2) and second in (1, 2) and first+second+seed not in (3, 6)
            assert length > 0 and top[h] < z < finish
            if first == 2:
                assert expected.pop(p) == (z, c)
            old = p
            # c+1 is itself a threshold. Each expansion advances it two places.
            t = bisect_left(a, c+1)
            assert a[t] == c+1
            agreement = a[t+2*h]-1
            if first == 2:
                second = 1
            elif h % 2:
                second = 3-second
            hits.append((z-top[h], second, first, agreement))
        assert not expected
        assert all(i[0] < j[0] for i, j in zip(hits, hits[1:]))
        if past:
            overlap = min(past_end, end)
            earlier = [r for r in past if r[0] < overlap and r[-1] >= a[2*h-1]]
            assert earlier == [r for r in hits if r[0] < overlap]
        past, past_end = hits, end
        # The first length with no recorded copy is still certified through end.
        i = 2*h-1
        while True:
            visit = next((r for r in hits if r[-1] >= a[i]), None)
            exact = int(visit is not None)
            payload = visit if exact else (end, 0, 0, 0)
            if i in starts:
                prev, values, _ = starts[i]
                if prev and exact:
                    assert values == payload
                elif prev or exact:
                    assert (values if prev else payload)[0] >= (payload if prev else values)[0]
                if (prev, values[0]) > (exact, payload[0]):
                    if not exact:
                        break
                    i += 1
                    continue
            starts[i] = (exact, payload, h)
            if not exact:
                break
            i += 1
    return starts


def short(data, a, count):
    # R_V(n) <= R_W(n+1). The W table gives a guaranteed direct search limit.
    ref = list(integers(data/"prefix_repeats.csv", HEAD))
    last = a[count]-1
    cap = next(z for _, begin, end, _, z, _ in ref if begin <= last+1 <= end)
    v = bytes(word_and_integral(cap+last+16)[0])
    out = {}
    for i in range(count):
        n = a[i]
        p = v.find(v[1:1+n], 2)
        assert p > 1 and p == v.find(v[1:a[i+1]], 2)
        c = n
        while v[p+c] == v[1+c]:
            c += 1
        out[i] = (1, (p-1, v[p-2], v[p-1], c), 0)
    return out


def proofs(table, s):
    cutoff = 2*3**11
    out = []
    for j, r in enumerate(table):
        if j < 2:
            continue
        h, kind, _, _, _, shift = r[:6]
        # For a given threshold follow the same type one height higher.
        x = (s[r[2]]+1)+6
        if x > shift:
            continue
        k = 0
        while True:
            y = s[x+1]-2 if x < cutoff else 15001*x//10000
            if y > shift:
                break
            k += 1
            x = y
        assert x <= shift
        lower = 14998**k//10000**k
        out.append((h, kind, max(cutoff, r[2]), k, lower, x, shift))
    return out


def literal(want, a, limit):
    w = bytes(word_and_integral(limit)[0][:limit])
    v = w[1:]
    for h, kind, begin, end, exact, z, outer, left, agree, _ in want:
        if not exact or z+agree+4 > len(v):
            continue
        assert v.find(v[:begin], 1) == v.find(v[:end], 1) == z
        assert (w[z-1], w[z]) == (outer, left)
        assert v[:agree] == v[z:z+agree] and v[agree] != v[z+agree]
    checked = 0
    for start in range(1, min(limit//20, 101)):
        for n in (5*start, 5*start+1, 6*start, 10*start, 5*start+77):
            y = start+n
            p = w.find(w[start:y], start+1, limit)
            q = w.find(w[1:y], 2, limit)
            assert (p == q == -1) or (p > start and q > 1 and p-start == q-1)
            checked += 1
    print(f"Literal tests on {checked} shifted windows in {limit:,} digits")


def run(args):
    path = args.data/"suffix_hits.csv"
    if args.raw:
        assert args.write
        lines = []
        for h in range(13, args.height+1):
            lines.extend(integers(args.raw/f"{h}.csv.suffix", RAW))
        compare(path, RAW, lines, True)
    height = max(r[0] for r in integers(path, RAW))
    # Validate the numerical input for S(x)/x used below.
    proof(args.data, [])
    degree = max(2*height+10, 58)
    driver = max(r[-1] for r in integers(path, RAW))
    while True:
        a, _, s = clocks(degree)
        if a[len(a)-2*height-5] > driver:
            break
        degree += 4
    observed = check_raw(args.data, height, a, s)
    observed.update(short(args.data, a, 25))
    out = []
    for i in range(max(observed)+1):
        if i not in observed:
            break
        exact, values, origin = observed[i]
        out.append(((i+1)//2, "ad"[i % 2], a[i], a[i+1]-1, exact, *values, origin))
        if not exact:
            break
    assert out[-1][4] == 0
    for t, r in enumerate(out):
        if t >= 2 and r[4]:
            assert r[5] >= 4*out[t-2][5]//3-1
        if t and r[4]:
            assert r[5] >= out[t-1][5]
        if r[4]:
            assert r[8]+1 in a and r[8] >= r[3]
    if args.direct:
        literal(out, a, args.direct)
    cert = proofs(out, s)
    compare(args.data/"suffix_returns.csv", RECORD, out, args.write)
    compare(args.data/"suffix_bounds.csv", PROOF, cert, args.write)
    best = max(cert, key=lambda t: t[4])
    print(f"V has exact first positive returns through length {out[-2][3]:,}")
    print(f"All lengths n >= {best[2]:,} have return distance >= {best[4]:,} n, "
          "also for starts 1 through floor(n/5)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--raw", type=Path)
    p.add_argument("--height", type=int, default=31)
    p.add_argument("--write", action="store_true")
    p.add_argument("--direct", type=int, default=500000)
    run(p.parse_args())
