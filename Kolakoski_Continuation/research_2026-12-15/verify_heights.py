#!/usr/bin/env python3
"""Full fixed-height counts, harmonic mass and last appearances, using integers."""
import argparse
import gzip
import hashlib
from array import array
from collections import Counter
from itertools import groupby
from pathlib import Path

from appearance import SMALL, small, large
from verify_complexity import DATA, compare, extend, rows
from verify_coverage import (identify, realize, direct_words, word_and_integral,
                             rectangles)

COUNTS = ("height,minimum,maximum,empty,single,words,total_length,squares,"
          "harmonic_lower_1e24,harmonic_upper_1e24")
COVER = ("height,word,reference,missing_empty,missing_single,driver,driver_key,"
         "prefix,last_words,length,phase,terminal,ordinal,position,margin,sha256")
SCALE = 10**24


def levels(data, name, height):
    if name == "strong":
        yield (0, 1, 0, 0, 1, 0, 0), array("q", [1])
    headers = rows(data/f"{name}_levels.csv")
    files = [data/f"{name}_hist.csv.gz"]
    if name == "single" and height > 30:
        files.append(data/"single31_hist.csv.gz")
    for path in files:
        if path == files[-1] and len(files) > 1:
            headers = rows(data/"single31.csv")
        with gzip.open(path, "rt") as stream:
            assert next(stream).rstrip() == "j,length,words"
            lines = (tuple(map(int, row.split(","))) for row in stream)
            for j, series in groupby(lines, lambda r: r[0]):
                h = j+(name == "strong")
                if h > height:
                    return
                jj, words, low, high, bins, mass, sq = map(int, next(headers).values())
                assert j == jj and words == 2 << j
                hist = array("q", [0])*(high+1)
                last = total = count = first = second = 0
                for _, v, m in series:
                    assert last < v and m > 0
                    hist[v] = m
                    last = v
                    total += m
                    count += 1
                    first += m*v
                    second += m*v*v
                assert hist[low] and not any(hist[:low])
                assert (total, count, last, first, second) == (words, bins, high, mass, sq)
                yield (h, words, low, high, bins, mass, sq), hist
        assert not next(headers, None)


def hinges(hist, stop):
    """The integer sum of (n-1-u)+ at n=1,...,stop."""
    count = total = 0
    size = len(hist)
    yield total
    for u in range(stop-1):
        if u < size:
            count += hist[u]
        total += count
        yield total


def totals(data, height):
    strong = levels(data, "strong", height)
    single = levels(data, "single", height)
    b, B = next(strong)
    c, C = next(single)
    out = [(0, 1, 1, 0, 2, 2, 2, 2, SCALE, SCALE)]
    for h in range(1, height+1):
        d, D = next(strong)
        e, E = next(single)
        assert d[0] == e[0] == h and d[1]*2 == e[1] == 2 << h
        a0 = b[-1]-c[-1]+d[-1]//2
        a1 = b[-1]+c[-1]//2-2*d[-1]+e[-1]//2
        assert not (d[-1] | c[-1] | e[-1]) & 1
        low = high = empty = term = length = squares = lower = loss = 0
        stop = max(b[3], c[3], d[3], e[3])+3
        denom = 2*3**h
        for n, (u, v, w, z) in enumerate(zip(*(hinges(t, stop) for t in (B, C, D, E)),
                                              strict=True), 1):
            x, y = 2*u-2*v+w, 2*u+v-4*w+z
            assert min(x, y) >= 0 and v >= w and 2*x+y == 3*(2*u-v)-(2*w-z)
            if not x+y:
                continue
            if not low:
                low = n
            high = n
            empty += x
            term += y
            length += (x+y)*n
            squares += (x+y)*n*n
            part, rem = divmod((2*x+y)*SCALE, denom*n)
            lower += part
            loss += bool(rem)
        assert low == b[2]+2 and high == e[3] and (empty, term) == (a0, a1)
        out.append((h, low, high, a0, a1, a0+a1, length, squares, lower, lower+loss))
        b, B, c, C = d, D, e, E
    return out


def full_codes(data, height):
    driver = word_and_integral(250000)[0]
    for h in range(1, min(height, SMALL)+1):
        yield from small(h, driver)
    if height > SMALL:
        yield from large(data, height, [], partial=height < 31)


def appearances(data, counts):
    result = []
    for h, group in groupby(full_codes(data, len(counts)-1), lambda r: r[0][0]):
        reference = 2*3**(h+2)
        driver = key = 0
        missing = [[0, 0], [0, 0]]
        best = [(), ()]
        ties = [0, 0]
        numbers = [0, 0]
        for code, hit, edge in group:
            _, phase, s, m, a, b, g, _ = code
            t = int(s != 0)
            numbers[t] += (a+1)*(b+1)
            if h > SMALL and hit[1] < reference:
                # Every nonmissing code is complete at the reference point.
                assert hit[1]-g+m+b+1 <= reference and hit[1] >= g+a
                continue
            early = [(p, z) for p, z, k, *_ in edge
                     if k & ~1 == phase and (not s or k % 2 == s-1)]
            if h > SMALL:
                assert not early and hit[1]-g+m > reference
            options = [*early, hit[:2]]
            if s and options[0][0]+1 > driver:
                driver, key = options[0][0]+1, phase+s-1
            for shift in (0, 1):
                for _, _, w, v in rectangles(m, a, b, (z for _, z in options),
                                              -shift, reference-shift, g):
                    missing[shift][t] += (w+1)*(v+1)
                x = 0
                for p, z in options:
                    reach = z+shift-g
                    if reach >= a:
                        break
                    x = max(x, reach+1)
                else:
                    raise AssertionError("a complete occurrence is required")
                record = (reach+m+b, m+a+b, phase, s, p, z, g+a)
                if not best[shift] or record[0] > best[shift][0]:
                    ties[shift] = 0
                if not best[shift] or record[0] >= best[shift][0]:
                    ties[shift] += a+1-x
                    best[shift] = max(best[shift], record)
        if h <= SMALL:
            assert tuple(numbers) == counts[h][3:5]
        else:
            assert missing[0] == missing[1] and sum(missing[0]) > 0
        for shift, label in enumerate("WK"):
            end, length, phase, s, p, z, gap = best[shift]
            assert (end > reference) == bool(sum(missing[shift]))
            v, r = realize(h, phase, s, True, True)
            assert (length, gap) == (len(v), r) and end-length == z+shift-gap
            assert identify(v) == (h, phase, s, gap)
            sha = hashlib.sha256(bytes(k+48 for k in v)).hexdigest()
            result.append((h, label, reference, *missing[shift], driver, key,
                           end, ties[shift], length, phase, s, p, z, gap, sha))
    return result


def direct(counts, covers, height):
    """Raw extensions only. Test (3), both totals and the last column of each tie."""
    cap = max(r[2] for r in counts[:height+1])
    size = max(max(r[2], r[7]) for r in covers[:2*height])
    w, _ = word_and_integral(size)
    rays = [w, b"\1"+w]
    moments = Counter()
    latest = Counter()
    tied = Counter()
    unseen = Counter()
    seen = 0
    for n, words in enumerate(direct_words(cap), 1):
        for v in words:
            h, _, s, _ = identify(v)
            if h > height:
                continue
            seen += 1
            moments[h, bool(s)] += 1
            for j in (1, 2):
                moments[h, j+1] += n**j
            if h == 0:
                continue
            if identify(v[:-1])[0] < h:
                # At the height increment, the last double or guard just arrived.
                widths = bytes(len(list(run)) for _, run in groupby(v))
                left = int(widths[0] == 1)
                right = int(widths[-1] == 1)
                y = widths[left:len(widths)-right]
                if h == 1:
                    assert n == 2
                else:
                    assert identify(y)[0] == h-1 and identify(y[:-1])[0] == h-2
                    assert right == int(y[-1] == 1) and left+sum(y)+right == n
            for k, ray in enumerate(rays):
                p = ray.find(v)
                assert p >= 0
                end = p+n
                if end > latest[h, k]:
                    latest[h, k] = end
                    tied[h, k] = 0
                if end == latest[h, k]:
                    tied[h, k] += 1
                if end > 2*3**(h+2):
                    unseen[h, k, bool(s)] += 1
    for h, _, _, a, b, _, f, g, *_ in counts[:height+1]:
        assert tuple(moments[h, k] for k in range(4)) == (a, b, f, g)
    for h, word, _, a, b, _, _, end, ties, *_ in covers[:2*height]:
        k = "WK".index(word)
        assert (unseen[h, k, False], unseen[h, k, True]) == (a, b)
        assert (latest[h, k], tied[h, k]) == (end, ties)
    print("literal fixed-height words", seen, "through height", height)


def interior_hierarchy(height):
    """Recover a key and interval from the word and a shorter marked tile."""
    nine = list(direct_words(9))[-1]
    assert (len(nine), min(map(sum, nine))) == (42, 13)
    tested = 0
    for h in range(height+1):
        seen = set()
        for key in range(2 << h):
            v = bytes([1+key%2])
            boundaries = []
            for k in range(1, h+1):
                x, start = {}, 0
                for p, digit in enumerate(v):
                    x[start] = p
                    start += digit
                boundaries.append(x)
                v = extend(v, 1+((key >> k) & 1))
            for a in range(len(v)):
                for b in range(a+1, len(v)+1):
                    w = v[a:b]
                    j, _, _, gap = identify(w)
                    assert j <= h
                    cut = a+gap
                    for k in range(h-1, h-j-1, -1):
                        cut = boundaries[k][cut]
                    record = w, key % (2 << (h-j)), cut
                    assert record not in seen
                    seen.add(record)
                    tested += 1
    print("distinct word and marked ancestor codes", tested)


def main(args):
    interior_hierarchy(7 if args.extended else 5)
    counts = totals(args.data, args.height)
    covers = appearances(args.data, counts)
    assert len(covers) == 2*args.height
    direct(counts, covers, min(args.height, 5 if args.extended else 4))
    print("count", counts[-1])
    print("last two", covers[-2:])
    if args.height == 31:
        compare(args.data/"height_counts.csv", COUNTS, counts, args.write)
        compare(args.data/"height_coverage.csv", COVER, covers, args.write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--height", type=int, choices=range(1, 32), default=31)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--write", action="store_true")
    main(parser.parse_args())
