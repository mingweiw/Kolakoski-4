#!/usr/bin/env python3
"""Shortest prefixes containing all smooth words of each given length."""
import argparse
import gzip
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from verify_complexity import DATA, compare, rows
from verify_coverage import (integers, GAPS, SCAN, BORDER, identify, direct_words,
                             realize, tile, word_and_integral)

HITS = "height,key,ordinal,position,width"
CODES = "height,phase,seed,minimum,left,right,margin,width"
RECORD = ("word,from_length,through_length,last_start,height,phase,seed,x,"
          "ordinal,position,margin,right")
SUMMARY = ("height,first_missing,omitted_codes,short_codes,keys,driver_read,"
           "sites_read")
SMALL = 12


def line(record):
    return ",".join(map(str, record))+"\n"


def combine(data, raw, height):
    with gzip.GzipFile(str(data/"first_hits.csv.gz"), "wb", compresslevel=6, mtime=0) as hits, \
            gzip.GzipFile(str(data/"appearance_codes.csv.gz"), "wb",
                          compresslevel=6, mtime=0) as codes:
        hits.write((HITS+"\n").encode())
        codes.write((CODES+"\n").encode())
        for h in range(SMALL+1, height+1):
            n = h+2
            with (raw/f"{n}.hits").open() as f:
                assert next(f).rstrip() == HITS[7:]
                for s in f:
                    hits.write(f"{h},{s}".encode())
            a = integers(raw/f"{n}.need", GAPS[2:])
            b = integers(raw/f"{n}.margins", "height,phase,seed,margin,width")
            for code, carry in zip(a, b, strict=True):
                assert code[:3] == carry[:3] and code[0] == h
                codes.write(line((*code, *carry[-2:])).encode())


def thresholds(data, height):
    scans, borders = defaultdict(list), defaultdict(list)
    for n, *row in integers(data/"coverage_scans.csv", SCAN):
        scans[n-2].append(row)
    for n, *row in integers(data/"coverage_edges.csv", BORDER):
        borders[n-2].append(row)
    result = {}
    for r in rows(data/"coverage.csv"):
        h = int(r["N"])-2
        if not SMALL < h <= height:
            continue
        assert int(r["scan_height"]) == h and r["x"] == r["y"] == "0"
        m = int(r["first_missing"])
        assert result.setdefault(h, m) == m
        assert len(scans[h]) == 2 and not any(scans[h][1][6:])
        assert scans[h][0][8] == m and scans[h][0][5] == h
        assert len(borders[h]) == 11 and all(e[-1] for e in borders[h])
    assert sorted(result) == list(range(SMALL+1, height+1))
    return result, scans, borders


def short_hist(data, threshold):
    """An independent count of all codes strictly below each cutoff."""
    expected = Counter()
    for name, index in (("strong", 2), ("single", 1)):
        for j, i, count in integers(data/(name+"_hist.csv.gz"), "j,length,words"):
            h, m = j+index, i+2
            if m < threshold.get(h, 0):
                if index == 2:
                    expected[h, 0, m] += 2*count
                    expected[h, 2, m] += 2*count
                else:
                    expected[h, 1, m] += count
    return expected


def small(h, driver):
    """Every code at low heights, with no threshold pruning."""
    edge = []
    hits = {}
    lookup = [tile(h, k) for k in range(2 << h)]
    z, phase = 0, (2 << h)-2
    for p, a in enumerate(driver):
        k = phase+a-1
        width, phase = lookup[k]
        if p < 3:
            edge.append((p, z, k, width, 1))
        else:
            hits.setdefault(k, (p, z, width))
        z += width
        if len(hits) == len(lookup):
            break
    else:
        raise ArithmeticError("increase the small driver")
    for phase in range(0, 2 << h, 2):
        for s in (0, 1, 2):
            v, g = realize(h, phase, s, False, False)
            w, pos = realize(h, phase, s, True, True)
            m, left = len(v), pos-g
            right = len(w)-m-left
            assert min(left, right) >= 0 and w[left:left+m] == v
            first = hits[phase+s-1] if s else min(hits[phase], hits[phase+1])
            yield (h, phase, s, m, left, right, g, first[2] if s else 0), first, edge


def groups(data, filename, header, start=SMALL+1, subtract=0):
    for j, group in groupby(integers(data/filename, header), lambda v: v[0]-subtract):
        if j >= start:
            yield j, group


def large(data, height, summary, *, partial=False):
    thresholds_by_h, scans, borders = thresholds(data, height)
    expected = short_hist(data, thresholds_by_h)
    hit_groups = groups(data, "first_hits.csv.gz", HITS)
    code_groups = groups(data, "appearance_codes.csv.gz", CODES)
    gaps = groups(data, "missing.csv.gz", GAPS, subtract=2)
    for h in range(SMALL+1, height+1):
        a, events = next(hit_groups)
        b, codes = next(code_groups)
        c, missing = next(gaps)
        assert a == b == c == h
        first = thresholds_by_h[h]
        D, _, M, _, end, _, seeds, cuts, *_ = scans[h][0]
        edge = borders[h][:3]
        hits, used, seen = {}, set(), set()
        last = 2
        current = edge[-1][1]+edge[-1][3]
        for _, key, p, z, width in events:
            assert key not in hits and 0 <= key < 2 << h
            assert p > last and z >= current and width > 0
            assert p != last+1 or z == current
            assert (p < M) == (z < end)
            hits[key] = (p, z, width)
            last, current = p, z+width
        count = 0
        for row in codes:
            _, phase, s, m, left, right, g, width = row
            assert 0 <= phase < 2 << h and phase % 2 == 0 and 0 <= s <= 2
            assert 0 <= g <= m-width and min(left, right) >= 0
            assert (width == 0) == (s == 0)
            if s:
                k = phase+s-1
                event = hits[k]
                used.add(k)
                assert event[2] == width
            else:
                event = min(hits[phase], hits[phase+1])
                used.update((phase, phase+1))
            if count < seeds+cuts:
                assert next(missing)[1:] == row[:6] and m >= first
                assert event[0] >= M and event[1]-g+m > D
            else:
                idx = 3*(phase//2)+s
                assert idx not in seen and m < first and event[0] < M-8
                seen.add(idx)
                expected[h, s, m] -= 1
                assert expected[h, s, m] >= 0
            count += 1
            yield row, event, edge
        assert not next(missing, None) and count == seeds+cuts+len(seen)
        assert len(hits) == len(used)
        summary.append((h, first, seeds+cuts, len(seen), len(hits), last+1, current))
        hits.clear()
        used.clear()
        seen.clear()
    if not partial:
        assert not next(hit_groups, None) and not next(code_groups, None)
    assert all(v == 0 for v in expected.values())


def candidates(code, hit, edge):
    """Only the first x for which a cut becomes necessary can set a record."""
    h, phase, s, m, left, right, g, _ = code
    early = [(p, z) for p, z, k, *_ in edge
             if k & ~1 == phase and (not s or k % 2 == s-1)]
    for shift in (0, 1):
        x = 0
        for p, z in (*early, hit[:2]):
            t = min(left, z+shift-g)
            if t >= x:
                yield shift, m+x, (z+shift-g-x, h, phase, s, x, p, z, g, right)
                x = t+1
            if x > left:
                break
        assert x == left+1


def records(data, height):
    cap = next(int(r["minimum"])+1 for r in rows(data/"strong_levels.csv")
               if int(r["j"]) == height-1)
    best = [{1: (2, 0, 0, 1, 0, 2, 2, 0, 0)}, {1: (1, 0, 0, 2, 0, 0, 0, 0, 0)}]
    summary = []

    def add(source):
        for code, event, edge in source:
            if code[3] > cap:
                continue
            for i, m, entry in candidates(code, event, edge):
                if m <= cap and entry > best[i].get(m, ()):
                    best[i][m] = entry

    driver = word_and_integral(250000)[0]
    for h in range(1, SMALL+1):
        add(small(h, driver))
    add(large(data, height, summary))
    output = []
    for word, table in zip("WK", best):
        u = -1
        for m, item in sorted(table.items()):
            if item[0] <= u:
                continue
            if u >= 0:
                output[-1][2] = m-1
            u = item[0]
            output.append([word, m, cap, *item])
    return output, summary


def record(out, word, n):
    return next(r for r in out if r[0] == word and r[1] <= n <= r[2])


def prefix(out, word, n):
    return n+record(out, word, n)[3]


def direct(out, cap):
    need = max(prefix(out, c, cap) for c in "WK")
    w = bytes(word_and_integral(need)[0][:need])
    for j, words in enumerate(direct_words(cap), 1):
        for name, text in zip("WK", (w, b"\1"+w)):
            seen = {}
            for i in range(len(text)-j+1):
                seen.setdefault(text[i:i+j], i)
                if len(seen) == len(words):
                    break
            assert seen.keys() == words
            assert max(seen.values())+j == prefix(out, name, j), (name, j)
    print(f"Exhaustive comparison of all smooth words up through length {cap}")


def verify(data, height, out, deep):
    for r in rows(data/"coverage.csv"):
        if int(r["N"]) <= height+2:
            word, m, D = r["word"], int(r["first_missing"]), int(r["sites"])
            assert prefix(out, word, m-1) <= D < prefix(out, word, m)
    checked = set()
    for word, m, through, u, h, phase, s, x, i, z, g, right in out:
        assert 1 <= m <= through and u+g+x == z+(word == "K")
        if not h or (h, phase, s, x) in checked:
            continue
        if deep or through == out[-1][2]:
            v, gap = realize(h, phase, s, False, False)
            w, start = realize(h, phase, s, True, True)
            assert g == gap and m == len(v)+x and u >= 0
            assert len(w)-start-(len(v)-g) == right
            a = w[start-gap-x:start-gap-x+m]
            assert identify(a) == (h, phase, s, g+x)
            assert a[x:] == v
            checked.add((h, phase, s, x))
    print(f"Checked all prefix thresholds and {len(checked)} distinct literal record witnesses")


def export(data, directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, header, suffix, columns in (("appearance_codes", CODES, "need", slice(0, 6)),
                                           ("first_hits", HITS, "hits", slice(1, None))):
        for h, group in groups(data, name+".csv.gz", header):
            with (directory/f"{h+2}.{suffix}").open("w") as f:
                f.write(line(header.split(",")[columns]))
                for row in group:
                    f.write(line(row[columns]))


def main(args):
    data = args.data
    if args.raw:
        assert args.write
        height = args.N-2
        combine(data, args.raw, height)
    else:
        height = max(int(r["height"]) for r in rows(data/"appearance_summary.csv"))
    out, stats = records(data, height)
    verify(data, height, out, args.deep)
    if args.direct:
        direct(out, args.direct)
    compare(data/"appearance.csv", RECORD, out, args.write)
    compare(data/"appearance_summary.csv", SUMMARY, stats, args.write)
    if args.export:
        export(data, args.export)
    if args.show:
        for r in out:
            print(line(r), end="")
    print(f"{len(out)} intervals for W and K combined, lengths 1 through {out[-1][2]}")
    for n in sorted({1, stats[-1][1], out[-1][2], *args.length}):
        if not 1 <= n <= out[-1][2]:
            raise SystemExit(f"length {n} outside certified range")
        print(f"Length {n}, least prefixes W {prefix(out,'W',n)}, K {prefix(out,'K',n)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("remove -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--N", type=int, default=33)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--direct", type=int, default=26)
    parser.add_argument("--deep", action="store_true")
    parser.add_argument("--length", type=int, nargs="+", default=[])
    parser.add_argument("--export", type=Path)
    main(parser.parse_args())
