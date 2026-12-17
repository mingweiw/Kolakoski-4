#!/usr/bin/env python3
"""Exact address losses, finite word bounds, and literal checks for sharp_windows.md."""
import argparse
import gzip
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path

from verify_complexity import DATA, compare, rows
from verify_coverage import identify
from verify_observations import word_and_integral

FIELDS = ("N,height,sites,full_deficit,trit_deficit,full_tv_x1e15,trit_tv_x1e15,"
          "full_pearson_x1e15,trit_pearson_x1e15")
WINDOW = ("N,length,sites,full_lower_height,full_upper_height,full_lower,full_upper,"
          "symmetric_lower_height,symmetric_upper_height,symmetric_lower,symmetric_upper")
SCALE = 10**15


def inputs(path, data):
    lines = list(reversed(list(rows(path))))
    n, k = int(lines[0]["N"]), len(lines)
    m = 2*3**n
    full = [abs(int(next(r["end_sum"] for r in rows(data/"prefix.csv")
                         if int(r["N"]) == n)))//2]
    paired = [0]
    profile = []
    last = None
    for j, r in enumerate(lines, 1):
        e = 3**(n-j)
        assert [int(r[x]) for x in ("N", "height", "sites", "expect")] == [n, j, m, e]
        measures = []
        for mode, a, expected in (("full", full, e), ("trit", paired, 2*e)):
            d, s, u = (int(r[mode+"_"+x]) for x in ("deficit", "square", "distinct"))
            assert a[-1] <= d < m and 0 < u <= m//expected
            assert d >= m-u*expected and u*s >= m*m
            assert 4*d*d*expected <= m*(s-m*expected)
            a.append(d)
            measures.append((s, u, F(s, m*expected)-1))
        assert full[j] >= paired[j]
        assert measures[0][2] >= measures[1][2]
        assert measures[1][1] <= measures[0][1] <= 2*measures[1][1]
        if last:
            for t, w in zip(measures, last):
                assert t[2] >= w[2] and w[1] <= t[1] <= 3*w[1]
        if j == n:
            raw = next(x for x in rows(data/"global.csv") if int(x["N"]) == n)
            assert measures[0][:2] == (int(raw["collision_numerator"]), int(raw["distinct"]))
        last = measures
        profile.append((n, j, m, full[j], paired[j], full[j]*SCALE//m, paired[j]*SCALE//m,
                        *(int(v[2]*SCALE) for v in measures)))
    return n, k, lines, (full, paired), profile


def lengths(data, k):
    """h-pairs consist of 1 propagated singleton and seed-2 pairs of heights 1..h."""
    hist = Counter({1: 1})
    with gzip.open(data/"seed_hist.csv.gz", "rt") as f:
        assert next(f).strip() == "h,length,pairs"
        it = (tuple(map(int, line.split(","))) for line in f)
        for j, group in groupby(it, key=lambda u: u[0]):
            for h, length, count in group:
                hist[length] += count
            nb, total = [0], [0]
            keys = sorted(hist)
            for x in keys:
                nb.append(nb[-1]+hist[x])
                total.append(total[-1]+x*hist[x])
            assert (nb[-1], total[-1]) == (2**j, 3**j)
            yield j, keys, nb, total
            if j == k:
                return
    raise ValueError("missing seed histogram")


def errors(layer, length):
    """Bounds on m times the error in (3), (4), in 3^h units before rescaling."""
    j, keys, nb, total = layer
    i = bisect_right(keys, length-1)
    upper = total[i]+(length-1)*(nb[-1]-nb[i])
    r = (length-1)//2
    lower = 7*(total[-1]-total[bisect_right(keys, r//4)])
    return upper, lower


def estimates(data, n, k, loss, samples):
    m = 2*3**n
    t = {l: [[0, 0, 0, m] for _ in loss] for l in samples}
    for layer in lengths(data, k):
        h = layer[0]
        mult = 2*3**(n-h)
        for l in samples:
            price, bad = errors(layer, l)
            for j, u in enumerate(loss):
                low = u[h]-bad*mult-(l-1)//2
                high = u[h]+price*mult
                opt = t[l][j]
                if low > opt[2]:
                    opt[0], opt[2] = h, low
                if high < opt[3]:
                    opt[1], opt[3] = h, high
    results = []
    for l in sorted(samples):
        for opt in t[l]:
            assert 0 <= opt[2] <= opt[3] <= m
        U, A = t[l]
        assert A[2] <= U[2] and A[3] <= U[3]
        if samples[l] is not None:
            # Internal windows vs m starts (including those reading through the end).
            tv = samples[l]
            assert U[2]-(l-1) <= m*tv <= U[3]+(l-1)
        results.append((n, l, m, *U, *A))
    return results


def measurement(sequence, length):
    count = Counter(sequence)
    d = F(length, len(sequence))  # length is the number of reference atoms
    tv = sum(max(F(0), v*d-1) for v in count.values())/length
    return tv, sum(v*v for v in count.values()), len(count)


def literal_addresses(w, starts, m, k):
    parent = [bisect_right(starts, i)-1 for i in range(m)]
    trit = [0 if w[p] == 1 else 1+i-starts[p] for i, p in enumerate(parent)]
    assert set(trit) <= {0, 1, 2}
    codes = [[0]*m]
    for j in range(k):
        a = codes[-1]
        codes.append([a[p]+c*3**j for p, c in zip(parent, trit)])
    return codes


def check_conditioning(w, starts, m, codes):
    for h, row in enumerate(codes[1:], 1):
        A = measurement(row[:m], 3**h)[0]
        t = m
        for j in range(1, h+1):
            t = bisect_right(starts, t-1)
            assert abs(F(t, m)-F(2, 3)**j) <= A
            eligible = []
            mod = 3**(h-j)
            for v in row[:m]:
                first = v//mod
                digit = first % 3
                if all((first//3**i) % 3 != 2 for i in range(j)):
                    eligible.append(2*(v % mod)+digit)
            target = [2*x+c-1 for x, c in zip(codes[h-j][:t], w)]
            assert eligible == target
            assert measurement(target, 2*mod)[0] <= (F(3, 2)**j)*A


def mark(v, i):
    labels = []
    while len(v) >= 2:
        t = []
        p = -1
        pos = 0
        for _, block in groupby(v):
            a = sum(1 for _ in block)
            if pos <= i < pos+a:
                p, offset = len(t), i-pos
            t.append(a)
            pos += a
        left, end = int(t[0] == 1), len(t)-int(t[-1] == 1)
        if not left <= p < end:
            break
        labels.append(0 if t[p] == 1 else 1+offset)
        v, i = t[left:end], p-left
    return labels


def literal_words(w, m, k, length, codes):
    f = Counter(w[i:i+length] for i in range(m))
    if length % 2:
        r = length//2
        parsed = {v: mark(v, r)[:k] for v in f}
        for i in range(m-r):
            labels = parsed[w[i:i+length]]
            v = 0
            for a in labels:
                v = 3*v+a
            assert v == codes[len(labels)][i+r]
    flipped = Counter()
    for v, c in f.items():
        flipped[v] += c
        flipped[bytes(3-a for a in v)] += c
    result = []
    for table, denom in ((f, 1), (flipped, 2)):
        excess = F(0)
        for v, count in table.items():
            h, _, s, _ = identify(v)
            excess += max(0, F(count, denom)-F(m, (1+int(bool(s)))*3**h))
        result.append(excess)
    assert result[1] <= result[0]
    return result


def direct(data, n, k, lines, loss):
    assert 5 <= n <= 10
    m = 2*3**n
    laws = list(lengths(data, k))
    points = {1, 2, 3, 5, 8, 9, 11, 13}
    for layer in laws:
        points.add(8*layer[1][-1]+1)
    w, s = word_and_integral(m+max(points)+2)
    w = bytes(w)
    codes = literal_addresses(w, s, m, k)
    for j, (r, code) in enumerate(zip(lines, codes[1:]), 1):
        labeled = [2*x+c-1 for x, c in zip(code, w)]
        for i, (mode, seq) in enumerate((("full", labeled), ("trit", code))):
            a, square, support = measurement(seq, (2-i)*3**j)
            assert m*a == loss[i][j]
            assert (square, support) == (int(r[mode+"_square"]), int(r[mode+"_distinct"]))
    for count in (m, m-1, m//2+17):
        check_conditioning(w, s, count, codes)
    old = [0, 0]
    for l in sorted(points):
        true = literal_words(w, m, k, l, codes)
        for layer in laws:
            h = layer[0]
            up, down = errors(layer, l)
            c = 2*3**(n-h)
            for j, value in enumerate(true):
                assert loss[j][h]-c*down-(l-1)//2 <= value <= loss[j][h]+c*up
                assert old[j] <= value
        old = true
    print(f"D_{n}, {len(points)} literal word lengths, both orientations, {k} levels")


def main(args):
    data = args.data
    source = args.raw/f"{args.N}.levels" if args.raw else data/"window_levels.csv"
    n, k, lines, loss, profile = inputs(source, data)
    points = {l: None for l in [1, 2, 3, 5, 8, 9, 11, 13]}
    if not args.raw:
        for r in rows(data/"window_samples.csv"):
            if r["word"] == "W":
                assert int(r["N"]) == n
                points[int(r["length"])] = F(int(r["tv_numerator"]), int(r["tv_denominator"]))
    results = estimates(data, n, k, loss, points)
    if not args.raw:
        compare(data/"address_profile.csv", FIELDS, profile, args.write)
        compare(data/"address_bounds.csv", WINDOW, results, args.write)
    if args.direct:
        direct(data, n, k, lines, loss)
    print(f"D_{n}, h={k}, full TV {loss[0][-1]/(2*3**n):.12g}, "
          f"trits only {loss[1][-1]/(2*3**n):.12g}, {len(results)} length bounds")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path)
    p.add_argument("--N", type=int, default=33)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--direct", action="store_true")
    p.add_argument("--write", action="store_true")
    main(p.parse_args())
