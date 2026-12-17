#!/usr/bin/env python3
"""First equal odd-shift pairs and complementary pairs in both classical rows."""
import argparse
import subprocess
from bisect import bisect_left
from pathlib import Path

from early_cuts import Sums
from first_repeat import COLUMNS
from verify_collisions import PAIRS, SPANS, Witness, envelope, maxima, witnesses
from verify_complexity import DATA, compare, rows
from verify_coverage import integers

BASE = 33
END = 2*3**BASE
MORE = (5, 19, 23)
POINTS = "height,ordinal,position,phase"
QUERIES = "x,h,t,start,image,phase"
CERT = "kind,h,complete,bound,W_finish,K_finish,excluded_after"
BAR = bytes.maketrans(b"\1\2", b"\2\1")


def small(word, kind, upto):
    """All cases for which the next derivative can be empty or a singleton."""
    for n in range(1, upto+1):
        seen = {}
        for b in range(len(word)-n+1):
            z = word[b:b+n]
            if kind == "odd":
                key, check = (z, b % 2), (z, 1-b % 2)
            else:
                key, check = z, z.translate(BAR)
            if check in seen:
                yield Witness(b, seen[check], n, 0, -1, -1)
                break
            seen.setdefault(key, b)
        else:
            raise AssertionError(n)


def read_pairs(opts):
    p = list(integers(DATA/"initial_pairs.csv", PAIRS))
    s = list(integers(DATA/"pair_spans.csv", SPANS))
    c = witnesses(p, s, BASE, 0)
    sources = []
    for name, header, index in (("extra_pairs", PAIRS, 0), ("extra_spans", SPANS, 1)):
        path = DATA/(name+".csv")
        if opts.extra:
            entries = [r for r in integers(opts.extra[index], header) if r[0] in MORE]
            compare(path, header, entries, opts.write)
        sources.append(list(integers(path, header)))
    pp, ss = sources
    assert tuple(r[0] for r in ss) == MORE
    assert all(r[1] == 48 << (r[0]//2) for r in ss)
    assert set(r for r in p if r[0] in MORE) == {
        r for r in pp if r[2] < (24 << (r[0]//2))}
    cc = witnesses(pp, ss, BASE, opts.literal, 48)
    larger = {r[0]:r for r in ss}
    spans = [larger.get(r[0], r) for r in s]
    assert [r[0] for r in spans] == list(range(1, 53))
    assert spans[-1][-2] == 0
    odd = {}
    w = Sums()
    w.generate(256)
    for name, word in (("W", bytes(w.letters)), ("K", b"\1"+w.letters)):
        odd[name] = [q for q in c[name]+cc[name] if q.h and (q.second-q.a) % 2]
        odd[name] += list(small(word, "odd", 2))
    return odd, spans


def cap(h):
    return (48 if h in MORE else 24) << (h//2)


def feasible(r):
    # An expansion starting at S(b)-1 must fit inside END. Each triple
    # sums to at least four. Keep a harmless extra unit of slack.
    return r.h and 4*(r.second//3)-1 < END


def targets(odd, spans):
    want = {0}
    for r in odd["W"]:
        if feasible(r):
            for z in (r.a, r.second):
                want.update((z, z+r.length))
    for h, count, _, _, x, *_ in spans:
        if count == cap(h):
            want.add(x)
    return sorted(want)


def queries(want, files):
    """Select paired checkpoints from two adjacent integration depths."""
    at, prior = 0, None
    for lo, hi in zip(*(integers(path, POINTS) for path in files)):
        h, t, x, c = lo
        j, s, y, p = hi
        assert (h, j) == (30, 31)
        assert s == t and c == p & ((2 << h)-1)
        assert t % 32768 == 0 and x <= y <= 2*x
        if prior is None:
            assert t == x == y == 0 and p == (4 << h)-2
        else:
            assert t == prior[1]+32768 and x > prior[2] and y > prior[3]
        while at < len(want) and want[at] < x:
            assert prior and prior[2] <= want[at]
            yield want[at], *prior
            at += 1
        if at == len(want):
            return
        prior = (h, t, x, y, p)
    raise AssertionError("checkpoint coverage")


def sums(opts, want):
    q = DATA/"opposite_queries.csv"
    if opts.cuts:
        compare(q, QUERIES, queries(want, opts.cuts), opts.write)
    numbers = DATA/"opposite_sums.csv"
    if opts.bin:
        with q.open("rb") as cmd:
            out = subprocess.check_output([str(opts.bin.resolve()), str(opts.depth),
                                           str(opts.jump)], stdin=cmd)
        if opts.write:
            numbers.write_bytes(out)
        else:
            assert out == numbers.read_bytes()
    records = list(integers(numbers, "x,Sx"))
    assert [x for x, y in records] == want
    ans = dict(records)
    query = list(integers(q, QUERIES))
    assert [r[0] for r in query] == want
    rank = {}
    for x, h, t, start, image, p in query:
        assert h == 30 and t % 32768 == 0 and start <= x and image <= ans[x]
        assert 0 <= p < 4 << h and not p % 2 and ((p >> (h+1)) & 1) == 1-start % 2
        assert rank.setdefault(t, (start, image, p)) == (start, image, p)
        assert x-start <= 32768*589623
    assert rank[0] == (0, 0, (4 << 30)-2)
    for (x, y), (u, v) in zip(records, records[1:]):
        length = u-x
        assert length+length//3 <= v-y <= 2*length-length//3
    s = Sums()
    through = 2_000_000
    s.generate(through)
    for x, y in records:
        if x > through:
            break
        assert s.cascade(x, 1) == y
    print(f"Checked {len(records)} requested sums, {len(rank)} paired checkpoints")
    return ans


def opposite(odd, image):
    u = Sums()
    u.generate(1024)
    w = bytes(u.letters)
    result = {name:list(small(word, "bar", 4)) for name, word in (("W", w), ("K", b"\1"+w))}
    for r in odd["W"]:
        if not feasible(r):
            continue
        a, b, n = r.a, r.second, r.length
        x, y = image[a], image[b]
        m = image[a+n]-x
        assert m == image[b+n]-y and n <= m <= 2*n
        assert (b-a) % 2
        for name in result:
            if a:
                delta = -int(name == "W")
                v = Witness(y+delta, x+delta, m+2, r.h+1, r.t, r.p)
            else:
                v = Witness(y, 0, m+1+int(name == "K"), r.h+1, r.t, r.p)
            if v.second < END:
                result[name].append(v)
    return result


def validate_tables(kind, tables, spans, image):
    bounds = maxima(len(spans)+1)
    for h, count, _, _, x, *_ in spans:
        complete = count < cap(h)
        last = x if kind == "odd" else image[x] if not complete else None
        bound = bounds[h+(kind == "bar")]
        if complete or last >= END:
            yield kind, h, int(complete), bound, "", "", "" if complete else last+1
            continue
        finish = []
        for name, table in tables.items():
            n = bound+(name == "K")
            k = bisect_left([r.last for r in table], n)
            assert k < len(table), (kind, name, h, n)
            b = table[k].second
            assert b+n <= last+1, (kind, name, h, n, last+1, b+n)
            finish.append(b+n)
        yield kind, h, 0, bound, *finish, last+1


def direct(kind, tables, limit):
    for name, table in tables.items():
        pos = next(r.second for r in table if limit <= r.last)
        s = Sums()
        s.generate(pos+limit+1)
        word = (b"\1" if name == "K" else b"")+bytes(s.letters)
        for n, z in enumerate(small(word, kind, limit), 1):
            r = next(r for r in table if n <= r.last)
            a, b = r.original, r.second
            assert b == z.second, (kind, name, n, b, z.second)
            if kind == "odd":
                assert (b-a) % 2 and word[a:a+n] == word[b:b+n]
            else:
                assert word[a:a+n].translate(BAR) == word[b:b+n]
    print(f"Direct {kind} searches in W and K agree through length {limit}")


def main(opts):
    odd, spans = read_pairs(opts)
    image = sums(opts, targets(odd, spans))
    cert = []
    for kind, events in (("odd", odd), ("bar", opposite(odd, image))):
        tables = {name:envelope(seq, END) for name, seq in events.items()}
        cert.extend(validate_tables(kind, tables, spans, image))
        direct(kind, tables, opts.direct)
        records = []
        for name, table in tables.items():
            records.extend((name, *r) for r in table)
            print(kind, name, len(table), table[-1])
        compare(DATA/(kind+"_collisions.csv"), COLUMNS, records, opts.write)
    compare(DATA/"opposite_checks.csv", CERT, cert, opts.write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--extra", nargs=2, type=Path)
    cli.add_argument("--cuts", nargs=2, type=Path)
    cli.add_argument("--bin", type=Path, help="sum_queries executable to evaluate paired checkpoints")
    cli.add_argument("--depth", type=int, default=21)
    cli.add_argument("--jump", type=int, default=16)
    cli.add_argument("--direct", type=int, default=120)
    cli.add_argument("--literal", type=int, default=5)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if args.write:
        assert args.extra and args.cuts and args.bin
    main(args)
