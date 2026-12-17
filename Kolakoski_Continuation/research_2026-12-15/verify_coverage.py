#!/usr/bin/env python3
"""From missing interior keys to exact gaps of the classical factor language."""
import argparse
import csv
import gzip
import hashlib
from array import array
from collections import Counter, defaultdict
from itertools import groupby, product
from pathlib import Path

from verify_complexity import DATA, compare, extend, rows
from verify_observations import word_and_integral

SCAN = ("N,sites,top,driver,last_begin,cover,height,missing_seeds,missing_cuts,"
        "minimum,phase,seed,ties")
BORDER = "N,ordinal,position,key,width,interior"
GAPS = "N,height,phase,seed,minimum,left,right"


def digit(phase, i):
    return 1 + ((phase >> i) & 1)


def identify(word):
    """Recover the cut colors from the raw word, checking smoothness."""
    history = []
    while len(word) > 1:
        widths = bytes(sum(1 for _ in run) for _, run in groupby(word))
        assert max(widths) <= 2
        left = int(widths[0] == 1)
        right = len(widths)-int(widths[-1] == 1)
        core_color = word[left]
        word = widths[left:right]
        history.append((word, core_color, left))
    phase = gap = 0
    for j, (core, color, guard) in enumerate(reversed(history), 1):
        assert gap <= len(core)
        phase |= ((color-1) ^ (gap & 1)) << j
        gap = guard + sum(core[:gap])
    return len(history), phase, word[0] if word else 0, gap


def realize(h, phase, seed, pad_left, pad_right):
    """Literal inverse derivative. Track the cut, not the left endpoint."""
    current = bytes([seed]) if seed else b""
    gap = 0
    for j in range(1, h+1):
        color = digit(phase, j)
        if gap & 1:
            color = 3-color
        a = pad_left or not current or current[0] == 1
        b = pad_right or not current or current[-1] == 1
        gap = sum(current[:gap])+a
        v = extend(current, color)
        if a:
            v = bytes([3-color])+v
        if b:
            end = color if len(current) % 2 == 0 else 3-color
            v += bytes([end])
        current = v
    return current, gap


def witness(h, phase, seed, size, left, right, x=0, y=0):
    v, cut = realize(h, phase, seed, True, True)
    assert len(v) == size+left+right and 0 <= x <= left and 0 <= y <= right
    w = v[left-x:len(v)-right+y]
    assert len(w) == size+x+y
    assert identify(w) == (h, phase, seed, cut-left+x)
    return w


def tile(h, key):
    v = bytes([digit(key, 0)])
    outgoing = 0
    for i in range(1, h+1):
        c = digit(key, i)
        outgoing |= ((c-1) ^ (len(v) & 1)) << i
        v = extend(v, c)
    return len(v), outgoing


def rectangles(s, left, right, cuts, begin, end, margin):
    """Disjoint rectangles of omissions, after all visible boundary copies."""
    boxes = []
    for cut in cuts:
        a = min(left, cut-margin-begin)
        b = min(right, end-(cut-margin+s))
        if min(a, b) >= 0:
            boxes.append((a, b))
    x = 0
    for last in sorted({left, *(a for a, _ in boxes)}):
        y = 1+max((b for a, b in boxes if a >= last), default=-1)
        if y <= right:
            yield x, y, last-x, right-y
        x = last+1


class Omissions:
    """A tent for every missing rectangle. Second differences are integers."""
    def __init__(self, h, cap):
        self.height = h
        self.cap = cap
        self.diff = array("q", [0])*(cap+2)
        self.mass = array("q", [0])*(cap+2)
        self.best = None

    def add(self, item, x, y, dx, dy):
        h, phase, seed, minimum, _, _ = item
        first = minimum+x+y
        if first > self.cap:
            return
        proposal = (first, item, x, y)
        if self.best is None or proposal < self.best:
            self.best = proposal
        weight = (1 if seed else 2)*3**(self.height-h)
        for k, sign in ((first, 1), (first+dx+1, -1), (first+dy+1, -1),
                        (first+dx+dy+2, 1)):
            if k <= self.cap:
                self.diff[k] += sign
                self.mass[k] += sign*weight

    def sample(self, points):
        length = count = rise = mass = slope = 0
        total = 2*3**self.height
        for target in sorted(set(points)):
            if target < 1 or target > self.cap:
                continue
            while length < target:
                length += 1
                rise += self.diff[length]
                count += rise
                slope += self.mass[length]
                mass += slope
                assert count >= 0 and 0 <= mass <= total
                assert (count == 0) == (length < self.best[0])
            yield length, count, mass, total


def combine(raw, end, data):
    """Concatenate independent C++ outputs. Reproducible gzip headers."""
    for source, name, header in (("report", "coverage_scans.csv", SCAN),
                                 ("edges", "coverage_edges.csv", BORDER),
                                 ("missing", "missing.csv.gz", GAPS)):
        path = data/name
        zipped = name.endswith(".gz")
        with (gzip.GzipFile(str(path), mode="wb", mtime=0)
              if zipped else path.open("wb")) as dst:
            dst.write((header+"\n").encode())
            for n in range(5, end+1):
                with (raw/f"{n}.{source}").open() as src:
                    assert next(src).strip() == (header if source == "report" else header[2:])
                    prefix = "" if source == "report" else f"{n},"
                    for line in src:
                        dst.write((prefix+line).encode())


def integers(path, header):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        assert next(f).rstrip() == header
        for line in f:
            yield tuple(map(int, line.rstrip().split(",")))


def missing(data):
    for n, group in groupby(integers(data/"missing.csv.gz", GAPS), lambda r: r[0]):
        yield n, (r[1:] for r in group)


def direct_keys(n, h, driver, cover, first, reported):
    # Independently propagate cuts by the prefix sums of *ordinary digits*.
    w, sums = word_and_integral(cover+10)
    positions = list(range(driver+1))
    codes = [a-1 for a in w[:driver]]
    for j in range(1, h+1):
        for k in range(driver):
            codes[k] |= (1-positions[k] % 2) << j
        positions = [sums[i] for i in positions]
    assert positions[-1] == cover
    seen = set(codes[3:-8])
    assert [tuple([k, positions[k], codes[k], positions[k+1]-positions[k],
                   int(codes[k] in seen)]) for k in [0, 1, 2, *range(driver-8, driver)]] == first
    i, k = 3, driver-8
    for level, want in reported.items():
        codes = []
        for t in range(i, k):
            cut, code = t, w[t]-1
            for j in range(1, level+1):
                code |= (1-cut % 2) << j
                cut = sums[cut]
            codes.append(code)
        assert set(range(2 << level))-set(codes) == want, (n, level)
        i, k = sums[i], sums[k]


def child_edges(h, edges):
    lower = []
    for _, pos, key, width, _ in edges:
        first = key >> 1
        a, phase = tile(h-1, first)
        lower.append((None, pos, first, a, None))
        if key & 1:
            second = phase | (first & 1)
            b, _ = tile(h-1, second)
            lower.append((None, pos+a, second, b, None))
            assert a+b == width
        else:
            assert a == width
    return lower


def edge_map(edges):
    by_code = defaultdict(list)
    for _, pos, key, _, _ in edges:
        by_code[key & ~1, 0].append(pos)
        by_code[key & ~1, 1+(key & 1)].append(pos)
    return by_code

def infer(n, seq, scan, edge, direct, bound, global_row):
    top_h = scan[0][6]
    sites, top, driver, last, cover = scan[0][1:6]
    assert sites == 2*3**n and last <= sites < cover
    assert top == int(global_row["complete_driver"])+1
    assert last+int(global_row["tail"]) == sites
    assert [e[0] for e in edge] == [0, 1, 2, *range(driver-8, driver)]
    assert edge[0][1:3] == (0, (2 << top_h)-1)
    assert edge[-1][1]+edge[-1][3] == cover
    assert last in {e[1] for e in edge[-4:]}
    for a, b in zip(edge, edge[1:]):
        if a[0]+1 == b[0]:
            assert a[1]+a[3] == b[1]
    assert [r[6] for r in scan] == list(range(top_h, top_h-len(scan), -1))
    assert not any(scan[-1][7:])
    for r in scan:
        assert r[:6] == scan[0][:6]
    # The two prefixes can differ only through a clipped occurrence.
    results = [Omissions(top_h, bound)]
    if any(not e[-1] for e in edge) or len(scan) > 2:
        results.append(Omissions(top_h, bound))
    first_edges = edge
    check_direct = {r[6]: set() for r in scan}
    levels = 0
    for h, items in groupby(seq, lambda r: r[0]):
        assert h == top_h-levels
        if levels:
            edge = child_edges(h+1, edge)
        by_code = edge_map(edge)
        missing_here = set()
        singles = cuts = ties = 0
        best = None
        previous = -1
        for phase, classes in groupby(items, lambda r: r[1]):
            assert previous < phase < 2 << h and phase % 2 == 0
            previous = phase
            seeds = []
            for item in classes:
                _, _, seed, size, left, right = item
                seeds.append(seed)
                assert size >= 2 and left >= 0 and right >= 0
                if seed:
                    singles += 1
                    k = phase+seed-1
                    if n <= direct:
                        check_direct[h].add(k)
                else:
                    cuts += 1
                if best is None or size < best[0]:
                    best = (size, phase, seed)
                    ties = 0
                ties += int(size == best[0])
                hits = by_code.get((phase, seed))
                if hits or n <= direct:
                    lo, offset = realize(h, phase, seed, False, False)
                    hi, start = realize(h, phase, seed, True, True)
                    assert len(lo) == size and start-offset == left
                    assert len(hi) == size+left+right and hi[left:left+size] == lo
                    assert identify(lo) == (h, phase, seed, offset)
                if hits:
                    if seed:
                        missing_here.add(phase+seed-1)
                    for k, result in enumerate(results):
                        for box in rectangles(size, left, right, hits, -k, sites-k, offset):
                            result.add(item, *box)
                else:
                    for result in results:
                        result.add(item, 0, 0, left, right)
            assert seeds in ([1], [2], [0, 1, 2])
        assert scan[levels][7:] == (singles, cuts, *best, ties)
        if h == top_h:
            assert missing_here == {e[2] for e in edge if not e[-1]}
        levels += 1
    assert levels == len(scan)-1
    if n <= direct:
        direct_keys(n, top_h, driver, cover, first_edges, check_direct)
    if len(results) == 1:
        results.append(results[0])
    return results


def complexity(data, wanted):
    """The strong-word formula. Use the first differences at histogram cells."""
    limit = max(wanted)
    counts = array("q", [0])*(limit+1)
    counts[0] = 1
    with gzip.open(data/"strong_hist.csv.gz", "rt") as src:
        assert next(src).strip() == "j,length,words"
        for line in src:
            _, size, num = map(int, line.split(","))
            if size <= limit:
                counts[size] += num
    answer = {}
    slope = value = 1
    for i in range(limit+1):
        if i in wanted:
            answer[i] = value
        value += slope
        slope += counts[i]
    assert len(answer) == len(wanted)
    return answer


def direct_words(end):
    """All smooth words, by testing both extensions against the previous sets."""
    levels = [{b""}]
    for _ in range(end):
        current = set()
        for word in levels[-1]:
            for a in (b"\1", b"\2"):
                v = word+a
                runs = bytes(sum(1 for _ in r) for _, r in groupby(v))
                if max(runs) <= 2:
                    d = runs[int(runs[0] == 1):len(runs)-int(runs[-1] == 1)]
                    if d in levels[len(d)]:
                        current.add(v)
        levels.append(current)
        yield current


def compare_raw(raw, n, cap, stats, witnesses):
    w = bytes(word_and_integral(2*3**n)[0][:2*3**n])
    for i, words in enumerate(raw[:cap], 1):
        for code, prefix in zip("WK", (w, b"\1"+w[:-1])):
            actual = {prefix[j:j+i] for j in range(len(prefix)-i+1)}
            assert actual <= words
            missing = words-actual
            h, d, a, b = stats[n, code, i]
            assert len(words) == h and len(missing) == d
            mass = 0
            for v in missing:
                depth, _, seed, _ = identify(v)
                weight = 3**depth*(2 if seed else 1)
                assert b % weight == 0
                mass += b//weight
            assert mass == a
            if i == len(witnesses[n, code]):
                assert witnesses[n, code] in missing


def check_codes(height):
    # Word by word, including the guarded short words. Recover the
    # entire family as independent choices of left and right offsets.
    actual = {b"", b"\1", b"\2"}
    checked = 0
    for h in range(1, height+1):
        new = set()
        for v in actual:
            for color in (1, 2):
                for a, b in product((0, 1), repeat=2):
                    word = extend(v, color)
                    if a:
                        word = bytes([3-color])+word
                    if b:
                        word += bytes([3-color if len(v) % 2 else color])
                    if len(word) > 1 and (not v or
                                          (a or v[0] == 2) and (b or v[-1] == 2)):
                        new.add(word)
        actual = new
        classes = defaultdict(set)
        for v in actual:
            j, phase, seed, gap = identify(v)
            assert j == h
            classes[phase, seed].add((gap, len(v)-gap))
        assert len(classes) == 3*2**h
        for (phase, seed), pairs in classes.items():
            lo, a = realize(h, phase, seed, False, False)
            hi, b = realize(h, phase, seed, True, True)
            assert pairs == set(product(range(a, b+1), range(len(lo)-a, len(hi)-b+1)))
        checked += len(actual)
    print(f"Independent inverse derivatives and cut codes agreed for {checked:,} words")


def sample_points(first, cap):
    pts = {1, first-1, first, first+1, cap}
    pts.update(first+(cap-first)*j//20 for j in range(1, 20))
    unit = 10**max(0, len(str(cap))-2)
    pts.update(range((first+unit-1)//unit*unit, cap+1, unit))
    return pts


def run(data, direct, exhaustive, write):
    limits = {int(r["j"])+1: int(r["minimum"])+1
              for r in rows(data/"strong_levels.csv")}
    totals = {int(r["N"]): r for r in rows(data/"global.csv")}
    scans, edges = defaultdict(list), defaultdict(list)
    for r in integers(data/"coverage_scans.csv", SCAN):
        scans[r[0]].append(r)
    for r in integers(data/"coverage_edges.csv", BORDER):
        edges[r[0]].append(r[1:])
    last = max(scans)
    assert set(scans) == set(edges) == set(range(5, last+1))
    assert 5 <= exhaustive <= min(last, 9)
    words = list(direct_words(max(limits[scans[n][0][6]] for n in range(5, exhaustive+1))))
    data_rows, profile, witnesses = [], [], {}
    done = []
    for n, seq in missing(data):
        done.append(n)
        scan = scans[n]
        height = scan[0][6]
        cap = limits[height]
        results = infer(n, seq, scan, edges[n], direct, cap, totals[n])
        cached = {}
        for code, result in zip("WK", results):
            assert result.best, (n, height, cap)
            first, item, x, y = result.best
            h, phase, seed = item[:3]
            assert first <= cap
            if result not in cached:
                v = witness(*item, x, y)
                points = range(1, cap+1) if n <= exhaustive else sample_points(first, cap)
                samples = list(result.sample(points))
                cached[result] = v, samples
            v, samples = cached[result]
            if n <= exhaustive:
                witnesses[n, code] = v
            assert len(v) == first
            for j, count, m, b in samples:
                profile.append((n, code, j, count, m, b))
            digits = v.translate(bytes.maketrans(b"\1\2", b"12"))
            digest = hashlib.sha256(digits).hexdigest()
            number = next(r[1] for r in samples if r[0] == first)
            data_rows.append((n, code, 2*3**n, height, cap, first, number, h, phase, seed,
                              x, y, digits[:32].decode(), digest))
            if n == last and code == "W":
                path = data/"first_gap.txt.gz"
                if write:
                    with gzip.GzipFile(str(path), mode="wb", mtime=0) as out:
                        out.write(digits+b"\n")
                with gzip.open(path, "rb") as src:
                    assert src.read() == digits+b"\n"
    assert done == list(range(5, last+1))
    full = complexity(data, {r[2] for r in profile})
    stats, samples = {}, []
    for n, name, i, count, a, b in profile:
        assert 0 <= count < full[i]
        if n <= exhaustive:
            stats[n, name, i] = (full[i], count, a, b)
            if i not in sample_points(next(r[5] for r in data_rows if r[:2] == (n, name)),
                                      limits[scans[n][0][6]]):
                continue
        samples.append((n, name, i, full[i], count, a, b))
    for n in range(5, exhaustive+1):
        compare_raw(words, n, limits[scans[n][0][6]], stats, witnesses)
    compare(data/"coverage.csv", "N,word,sites,scan_height,exact_through,first_missing,"
            "missing_at_first,height,phase,seed,x,y,first_32,sha256", data_rows, write)
    compare(data/"coverage_profile.csv", "N,word,length,smooth,missing,"
            "missing_mass_numerator,denominator", samples, write)
    print(f"Checked N=5 to {last}, direct keys through {direct}, all raw windows through N={exhaustive}")
    print(f"At D_{last}, first missing lengths W, K = {data_rows[-2][5]}, {data_rows[-1][5]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--direct", type=int, default=10)
    parser.add_argument("--exhaustive", type=int, default=7)
    parser.add_argument("--classes", type=int, default=5)
    parser.add_argument("--raw", type=Path, help="directory of N.edges, N.report, N.missing")
    parser.add_argument("--last", type=int, default=33)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("remove -O")
    if args.raw:
        assert args.write
        combine(args.raw, args.last, args.data)
    check_codes(args.classes)
    run(args.data, args.direct, args.exhaustive, args.write)
