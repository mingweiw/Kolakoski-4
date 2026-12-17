#!/usr/bin/env python3
"""Certificates and small literal comparisons for split_maps and split_search."""
import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path

from early_cuts import Sums
from tail_classes import integrate
from verify_complexity import DATA
from verify_scales import RAW, compare_cuts, replay

N = 1 << 24
CAP = 9_713_530_965_254_363
HEAD = {
    "exits": "distance,exit_step,high,count,first,last,sum_starts",
    "pairs": "pairs,count,first,last,sum_starts,constant_1,constant_2",
    "integers": "map,distance,exit_step,high,count,first,last,sum_starts",
    "details": "start,distance,exit_step,high,last_left,last_word_code",
    "starts": "start,pairs,colors,failed_at,next",
    "sums": RAW,
}


def recurrent(trim, mark):
    """Direct finite graph with or without a persistent digit-one interval."""
    graph = defaultdict(list)
    for length in range(1, 9 if trim else 6):
        for w in map("".join, product("12", repeat=length)):
            if "111" in w or "222" in w:
                continue
            for c in "12":
                u = integrate(w, c)[1:]
                if trim:
                    u = u[:-1]
                if not mark:
                    graph[w].append((c, u))
                else:
                    for r in range(1, len(w)-trim):
                        if w[r] == "1":
                            s = sum(map(int, w[:r]))-1
                            if u[s] == "1":
                                graph[w, r].append((c, (u, s)))
    arcs = set()
    for v in graph:
        for c, x in graph[v]:
            stack = [x]
            seen = set()
            while stack:
                cur = stack.pop()
                if cur == v:
                    arcs.add((v, c, x))
                    break
                if cur not in seen:
                    seen.add(cur)
                    stack.extend(z for _, z in graph.get(cur, []))
    return arcs


def graphs():
    both = recurrent(1, False)
    single = recurrent(0, False)
    assert len(both) == 13 and len(single) == 5
    assert {len(w) for w, _, _ in both} == {3, 4, 5}
    assert recurrent(1, True) == {(("212", 1), "2", ("212", 1))}
    assert recurrent(0, True) == {(("21", 1), "2", ("21", 1))}
    for t in ("1", "2"):
        v = integrate("1221", t)[1:-1]
        assert integrate(v, t)[1:-1] == "1221"
        assert integrate(v, str(3-int(t)))[1:-1] == "2112"
    print("Marked cycles 212 and 21, unmarked graphs with 13 and 5 recurrent arrows")


def literal(n):
    """Ordinary run generator and S on both endpoints at each step."""
    assert 4 <= n <= 2048
    s = Sums()
    s.generate(n+6)
    buckets = defaultdict(list)
    pairs = defaultdict(list)
    for p in range(n):
        if s.letters[p:p+4] == b"\1\2\2\1":
            x = p
            j = code = 0
            while True:
                pairs[j].append((p, code))
                y = s(x)+1
                assert (x%2 == y%2) == ((s(x)-x)%2 == 1)
                if x%2 != y%2:
                    break
                code |= (1-x%2) << j
                x = s(y)+1
                j += 1
                assert x < 100_000_000
        for l in range(1, 7):
            x, y = p, p+l
            j = 0
            while 1 <= y-x <= 6:
                x, y = s(x)+1, s(y)-1
                assert y < 100_000_000
                j += 1
            buckets[l, j, int(y-x > 6)].append(p)
        for name, d in (("F", 1), ("G", -1)):
            if name == "G" and not p:
                continue
            # A duplicate is ruled out as soon as the adjacent distance grows.
            x, y, j = p, p+1, 0
            while y-x == 1:
                x, y = s(x)+d, s(y)+d
                assert y < 100_000_000
                j += 1
            buckets[name, 0, j-1, 0].append(p)
            for l in range(1, 4):
                if d < 0 and (l > p or p == 1):
                    continue
                x, y, j = p, p+d*l, 0
                while 1 <= d*(y-x) <= 3:
                    x, y = s(x)+d, s(y)
                    j += 1
                    assert max(x, y) < 100_000_000
                buckets[name, l, j, int(d*(y-x) > 3)].append(p)
    result = {k: [HEAD[k]] for k in ("pairs", "exits", "integers")}
    for k, v in sorted(buckets.items(), key=lambda entry: (len(entry[0]), entry[0])):
        row = (*k, len(v), min(v), max(v), sum(v))
        result["integers" if len(k) == 4 else "exits"].append(",".join(map(str, row)))
    for j in range(max(pairs)+2):
        v = pairs[j]
        xs = [x for x, _ in v]
        row = (j, len(v), min(xs, default=0), max(xs, default=0), sum(xs),
               sum(j > 0 and b == 0 for _, b in v), sum(j > 0 and b+1 == 1 << j for _, b in v))
        result["pairs"].append(",".join(map(str, row)))
    print(f"Literal trajectories from {n} starts, generated {len(s.letters)} digits")
    return result


def read(folder, key):
    lines = (folder/("split_"+key+".csv")).read_text().splitlines()
    assert lines[0] == HEAD[key], key
    for line in lines[1:]:
        values = line.split(",")
        assert len(values) == len(HEAD[key].split(","))
        yield tuple(i if i in ("F", "G") else int(i) for i in values)


def counts(row, n=N):
    c, a, b, total = row
    assert 0 < c <= b-a+1 and 0 <= a <= b < n
    assert (c == 1) == (a == b)
    assert c*a+c*(c-1)//2 <= total <= c*b-c*(c-1)//2


def detail_rows(folder):
    exits, terminals = {}, {}
    for key, table, length in [("exits", exits, 3), ("integers", terminals, 4)]:
        for v in read(folder, key):
            k, row = v[:length], v[length:]
            assert k not in table and k[-1] in (0, 1)
            counts(row)
            table[k] = row
        assert list(table) == sorted(table)
    cases = [(exits, (l,), 0) for l in range(1, 7)]
    for l in range(4):
        cases.extend([(terminals, ("F", l), 0), (terminals, ("G", l), (1, 2, 2, 3)[l])])
    for table, code, start in cases:
        part = {k[-2:]: v for k, v in table.items() if k[:-2] == code}
        assert sum(c for c, *_ in part.values()) == N-start
        assert sum(v[-1] for v in part.values()) == (N-start)*(N-1+start)//2
        assert min(v[1] for v in part.values()) == start and max(v[2] for v in part.values()) == N-1
        if len(code) == 1 and code[0] in (1, 2, 6):
            assert all(k[1] == int(code[0] == 6) for k in part)
        if len(code) == 2 and code[1] == 0:
            assert all(k[1] == 0 for k in part)
        print(*code, "last step", max(j for j, _ in part),
              "high", sum(v[0] for k, v in part.items() if k[1]))
    details = defaultdict(list)
    finished = {}
    previous = 0
    for p, l, j, h, x, w in read(folder, "details"):
        assert j > 30 and previous <= x and 2 <= w < 128 and (p, l) not in finished
        previous = x
        length = w.bit_length()-1
        value = length+w.bit_count()-3
        assert value <= 0 if not h else value >= 7
        details[l, j, h].append(p)
        finished[p, l] = j, h, x, w
    assert set(details) == {k for k in exits if k[1] > 30}
    for k, ps in details.items():
        assert exits[k] == (len(ps), min(ps), max(ps), sum(ps))
    rare = {}
    previous = 0
    for p, j, b, x, y in read(folder, "starts"):
        assert p not in rare and 15 <= j and 0 <= b < 1 << j
        assert previous <= x < y <= 2*x+1 and (x-y)%2 == 1
        assert finished[p, 4][0] > 2*j+2
        rare[p] = j, b, x, y
        previous = x
    pair_rows = list(read(folder, "pairs"))
    for k, (j, c, a, b, total, lo, hi) in enumerate(pair_rows):
        assert k == j and 0 <= lo+hi <= c
        if j:
            assert c <= pair_rows[j-1][1]
        if c:
            counts((c, a, b, total))
        else:
            assert k == len(pair_rows)-1 and not (a or b or total or lo or hi)
        if j >= 15:
            ps = [p for p, (t, *_more) in rare.items() if t >= j]
            assert (c, a, b, total) == (len(ps), min(ps, default=0), max(ps, default=0), sum(ps))
            for i, expected in ((0, lo), (2**j-1, hi)):
                assert sum(rare[p][1] % 2**j == i for p in ps) == expected
    print("Rare exits", len(finished), "long pairs", len(rare))
    return finished, rare, terminals


def requests(finished, rare, terminals):
    """Both endpoints of the longest split tests, using just S on integers."""
    tracks = {}
    def add(x, shift, n):
        if x and n:
            tracks[x, shift] = max(n, tracks.get((x, shift), 0))
    keep = {}
    for (p, l), (j, *_) in finished.items():
        if j >= 38 or (l == 4 and p in rare):
            add(p, 1, j)
            add(p+l, -1, j)
            keep[p, l] = finished[p, l]
    last = {}
    for (name, l, j, hi), (count, first, *_rest) in sorted(terminals.items()):
        tag = (name, l, hi)
        last[tag] = (first, j)
    for (name, l, _), (p, j) in last.items():
        d = 1 if name == "F" else -1
        add(p, d, j+int(l == 0))
        add(p+d*l if l else p+1, 0 if l else d, j+int(l == 0))
    return keep, last, tracks


def certificates(folder, info, args):
    keep, last, tracks = requests(*info)
    if args.request:
        lines = ["x,shift,steps"] + [f"{x},{d},{j}" for (x, d), j in sorted(tracks.items())]
        args.request.write_text("\n".join(lines)+"\n")
        return
    table = list(read(folder, "sums"))
    direct = 30_000_000 if args.extended else 1_000_000
    sums = {0: 0}
    s = Sums()
    previous = 0
    for x, y, h, t, base, image, phase in table:
        assert previous < x <= CAP and base <= x < y <= 2*x and base <= image <= y
        assert h == 30 and phase < 4 << h and phase%2 == 0
        assert (phase//2)%2 != t%2 and phase >> (h+1) != base%2
        assert previous == 0 or (x-previous <= y-sums[previous] <= 2*(x-previous))
        if x <= direct:
            assert s(x) == y
        sums[x] = y
        previous = x
    seen = {0}
    for (x, d), n in tracks.items():
        for j in range(n):
            if x > CAP:
                break
            seen.add(x)
            x = sums[x]+d
    assert seen == set(sums)
    for (p, l), (j, high, last_x, w) in keep.items():
        x, y = p, p+l
        for k in range(j):
            assert 1 <= y-x <= 6
            if k+1 == j:
                assert x == last_x and y-x == w.bit_length()-1
            x, y = sums[x]+1, sums[y]-1
        assert y-x == w.bit_count()-3+w.bit_length()-1
        assert y-x >= 7 if high else y-x <= 0
    for p, (j, b, last_x, last_y) in info[1].items():
        x, y = p, p+4
        for k in range(j):
            assert y-x == 4 and ((b >> k) & 1) == 1-x%2
            prev = x
            x, y = sums[x]+1, sums[y]-1
            assert x%2 == prev%2 and y-x == 4
            x, y = sums[x]+1, sums[y]-1
        assert (x, sums[x]+1) == (last_x, last_y) and x%2 != last_y%2
    for (name, l, high), (p, j) in last.items():
        d = 1 if name == "F" else -1
        x, y = p, p+d*l if l else p+1
        for k in range(j+int(l == 0)):
            if l:
                assert 1 <= (y-x)*d <= 3
            else:
                assert y-x == 1
            x, y = sums[x]+d, sums[y]+(0 if l else d)
        if l:
            assert (y-x)*d >= 4 if high else (y-x)*d <= 0
        else:
            assert y-x == 2
    if args.cuts:
        compare_cuts(table, args.cuts)
    if args.bin:
        replay(table, args.bin, args.depth)
    print(len(table), "sums tested,", len(keep), "long separations,", len(last),
          "extreme integer comparisons")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=DATA)
    p.add_argument("--request", type=Path)
    p.add_argument("--cuts", type=Path, nargs=2)
    p.add_argument("--bin", type=Path)
    p.add_argument("--depth", type=int, default=21)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    graphs()
    if args.extended:
        literal(2048)
    info = detail_rows(args.folder)
    certificates(args.folder, info, args)


if __name__ == "__main__":
    main()
