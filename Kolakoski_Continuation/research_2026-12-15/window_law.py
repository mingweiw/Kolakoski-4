#!/usr/bin/env python3
"""Exact total variation of all windows of one prefix against the smooth law."""
import argparse
import gzip
import shutil
import sys
from array import array
from collections import Counter
from fractions import Fraction
from itertools import groupby
from pathlib import Path

from verify_complexity import DATA, compare, rows
from verify_observations import word_and_integral

HEAD = ("length,smooth,missing_W,missing_mass_W,shortage_W,below_W,"
        "missing_K,missing_mass_K,shortage_K,below_K")
PACKED = ("length,d2_smooth,d2_missing_W,d2_missing_mass_W,d2_shortage_W,d2_below_W,"
          "d2_change_missing,d2_change_missing_mass,d2_change_shortage,d2_change_below")
SAMPLE = ("N,word,length,windows,smooth,missing,missing_mass_numerator,shortage,below,"
          "tv_numerator,tv_denominator,tv_x1e15")


def pack(path, dest):
    with path.open() as src, gzip.GzipFile(str(dest), "wb", mtime=0) as out:
        assert next(src).strip() == HEAD
        out.write((PACKED+"\n").encode())
        last = slope = [0]*9
        for i, line in enumerate(src, 1):
            x, *a = map(int, line.split(","))
            assert i == x and len(a) == 9
            for j in range(5, 9):
                a[j] -= a[j-4]
            diff = [v-u for v, u in zip(a, last)]
            values = [x]+[v-u for v, u in zip(diff, slope)]
            out.write((",".join(map(str, values))+"\n").encode())
            last, slope = a, diff


def unpack(path):
    with gzip.open(path, "rt") as src:
        assert next(src).strip() == PACKED
        slope, value = [0]*9, [0]*9
        for i, line in enumerate(src, 1):
            x, *a = map(int, line.split(","))
            assert i == x and len(a) == 9
            for j in range(9):
                slope[j] += a[j]
                value[j] += slope[j]
            yield (x, *value[:5], *(value[j]+value[j-4] for j in range(5, 9)))


def literal(n, upto):
    """Independent raw counts for both prefixes, with all words extended directly."""
    D = 2*3**n
    W = bytes(word_and_integral(D)[0][:D])
    levels = [{b"": D}]
    for i in range(1, upto+1):
        layer = {}
        for base in levels[-1]:
            for suffix in (b"\1", b"\2"):
                v = base+suffix
                if i == 1:
                    layer[v] = D//2
                    continue
                r = bytes(sum(1 for _ in t) for _, t in groupby(v))
                if max(r) > 2:
                    continue
                d = r[int(r[0] == 1):len(r)-int(r[-1] == 1)]
                target = levels[len(d)].get(d)
                if target:
                    assert target % 3 == 0
                    layer[v] = target//3
        levels.append(layer)
        answer = [i, len(layer)]
        assert sum(layer.values()) == D
        for word in (W, b"\1"+W[:-1]):
            freq = Counter(word[j:j+i] for j in range(D-i+1))
            assert set(freq) <= layer.keys()
            m = a = b = c = 0
            for v, e in layer.items():
                f = freq[v]
                if f == 0:
                    m += 1
                    a += e
                if f*D < e*(D-i+1):
                    c += e
                    b += e-f
            answer.extend((m, a, b, c))
        yield tuple(answer)


def from_file(path):
    with path.open() as src:
        assert next(src).strip() == HEAD
        for line in src:
            yield tuple(map(int, line.split(",")))


def strong_counts(data, cap):
    diff = array("q", [0])*(cap+1)
    diff[0] = 1
    with gzip.open(data/"strong_hist.csv.gz", "rt") as f:
        assert next(f).strip() == "j,length,words"
        for line in f:
            j, i, n = map(int, line.split(","))
            if i <= cap:
                diff[i] += n
    p = slope = 1
    for i in range(1, cap+1):
        p += slope
        slope += diff[i-1]
        yield p


def tv(D, length, group):
    denominator = D*(D+1-length)
    missing, mass, shortage, below = group
    numerator = D*shortage-(length-1)*below
    assert mass*(D+1-length) <= numerator < denominator
    return numerator, denominator


def sample(n, row, index):
    i, smooth = row[:2]
    D = 2*3**n
    part = row[2+4*index:6+4*index]
    a, b = tv(D, i, part)
    return (n, "WK"[index], i, D+1-i, smooth, *part, a, b, a*10**15//b)


def levels(path, data, write):
    table = list(rows(path))
    n = int(table[0]["N"])
    D = 2*3**n
    source = next(x for x in rows(data/"coverage.csv") if int(x["N"]) == n)
    h, cap, first = (int(source[k]) for k in ("scan_height", "exact_through", "first_missing"))
    assert len(table) == h
    mins = {int(r["j"])+1: int(r["minimum"])+1 for r in rows(data/"strong_levels.csv")}
    lo, hi = Fraction(1), Fraction(1)
    bands = []
    prev = 0
    for j, source in enumerate(reversed(table), 1):
        r = {k: int(v) for k, v in source.items()}
        e = 3**(n-j)
        assert (r["N"], r["sites"], r["height"], r["expect"]) == (n, D, j, e)
        assert D < r["cover"] <= D+2**j and r["cover"] >= prev
        prev = r["cover"]
        for k in "012":
            a, b = r["inside"+k], r["max"+k]
            assert 0 <= a <= r["min"+k] <= b and r["min"+k]-a <= 7
            assert (r["min"+k] == 0) == (r["absent"+k] > 0)
            scale = 2*e if k == "0" else e
            lo, hi = min(lo, Fraction(a, scale)), max(hi, Fraction(b, scale))
        if j == 1:
            # At height zero a singleton count is obtained from the
            # prefix discrepancy. K differs by at most one occurrence.
            delta = abs(int(next(x for x in rows(data/"prefix.csv") if int(x["N"]) == n)["end_sum"]))
            lo = min(lo, Fraction(D-delta-2, D))
            hi = max(hi, Fraction(D+delta+2, D))
        bands.append((n, j, mins[j], lo.numerator, lo.denominator, hi.numerator,
                      hi.denominator, lo.numerator*10**12//lo.denominator,
                      -(-hi.numerator*10**12//hi.denominator)))
    if data is not None and path == data/"window_levels.csv":
        compare(data/"window_bounds.csv",
                "N,height,through,lower_num,lower_den,upper_num,upper_den,lower_x1e12,upper_x1e12",
                bands, write)
    return n, h, cap, first


def analyze(data, stream, n, h, cap, first, write, direct, saved):
    D = 2*3**n
    tests = {(int(r["length"]), r["word"]): r for r in rows(data/"coverage_profile.csv")
             if int(r["N"]) == n}
    points = {i for i in range(1, 13)} | {first-1, first, cap}
    points.update(int(r["minimum"])+1 for r in rows(data/"strong_levels.csv"))
    for step in (1, 10, 100, 1000, 10000, 100000, 1000000):
        points.update(step*j for j in range(1, 11))
    checks = list(literal(n, direct)) if direct else []
    bounds = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10**4, 2*10**4,
              5*10**4, 10**5, 2*10**5, 5*10**5, 10**6, 2*10**6, 5*10**6,
              10**7, 2*10**7, 5*10**7, 10**8, 2*10**8]
    crossings = [0, 0]
    results, thresholds = [], []
    old = [(0, 0)]*2
    largest = [0, 0]
    length = 0
    full = strong_counts(data, cap)
    for row in stream:
        i, size = row[:2]
        assert i == length+1 and i <= cap and size == next(full)
        length = i
        if i <= direct:
            assert row == checks[i-1], (i, row, checks[i-1])
        assert abs(row[2]-row[6]) <= 1 and abs(row[4]-row[8]) <= 1
        both = []
        for j, name in enumerate("WK"):
            info = row[2+j*4:6+j*4]
            missing, mass, shortage, below = info
            assert 0 <= missing < size and (missing == 0) == (i < first)
            assert 0 <= mass <= shortage <= below < D
            assert (mass == 0) == (missing == 0)
            assert mass % (3**(n-h)) == below % (3**(n-h)) == 0
            if i == 1 and j == 0:
                delta = next(x for x in rows(data/"prefix.csv") if int(x["N"]) == n)
                assert 2*shortage == abs(int(delta["end_sum"]))
            num, den = tv(D, i, info)
            both.append(num)
            # Remove the last starting site, then project n+1 to n.
            # TV can decrease by at most 1/(D+2-i).
            if i > 1:
                old_num, was_missing = old[j]
                assert old_num*(D+1-i) <= num*(D+2-i)+D*(D+1-i)
                assert was_missing <= missing
            old[j] = (num, missing)
            largest[j] = max(largest[j], num*10**15//den)
            while crossings[j] < len(bounds) and num*10**9 >= bounds[crossings[j]]*den:
                thresholds.append((n, name, bounds[crossings[j]], i, num, den))
                crossings[j] += 1
            if (i, name) in tests:
                r = tests.pop((i, name))
                assert (size, missing) == (int(r["smooth"]), int(r["missing"]))
                assert mass*int(r["denominator"]) == D*int(r["missing_mass_numerator"])
            if i in points:
                results.append(sample(n, row, j))
        assert abs(both[0]-both[1]) <= D  # at most one replacement
    assert not tests and length == cap
    if saved:
        compare(data/"window_samples.csv", SAMPLE, results, write)
        compare(data/"window_thresholds.csv",
                "N,word,threshold_x1e9,first_length,tv_numerator,tv_denominator", thresholds, write)
    print(f"D_{n}, checked {length:,} lengths for both words. Largest TV times 10^15: {largest}")


def main(args):
    data = args.data
    packed = data/"window_law.csv.gz"
    if args.length or args.export:
        assert not args.raw
        n = int(next(rows(data/"window_levels.csv"))["N"])
        print(HEAD if args.export else SAMPLE)
        wanted = set(args.length or ())
        for row in unpack(packed):
            if args.export:
                print(*row, sep=",")
            elif row[0] in wanted:
                for j in range(2):
                    print(*sample(n, row, j), sep=",")
                wanted.remove(row[0])
                if not wanted:
                    break
        if wanted:
            raise SystemExit(f"lengths outside saved range: {sorted(wanted)}")
        return
    if args.raw:
        prefix = args.raw/str(args.N)
        path = prefix.with_suffix(".levels")
        stream = from_file(prefix.with_suffix(".law"))
        if args.write:
            shutil.copyfile(path, data/"window_levels.csv")
            path = data/"window_levels.csv"
            pack(prefix.with_suffix(".law"), packed)
            def either():
                for got, want in zip(unpack(packed), stream, strict=True):
                    assert got == want
                    yield got
            raw = either()
        else:
            raw = stream
    else:
        path = data/"window_levels.csv"
        raw = unpack(packed)
    n, h, cap, first = levels(path, data, args.write)
    if args.direct and n > 12:
        raise SystemExit("use a small raw replay with --direct")
    analyze(data, raw, n, h, cap, first, args.write, args.direct, path == data/"window_levels.csv")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("remove -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--N", type=int, default=33)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--direct", type=int, default=0)
    parser.add_argument("--length", type=int, nargs="+")
    parser.add_argument("--export", action="store_true")
    main(parser.parse_args())
