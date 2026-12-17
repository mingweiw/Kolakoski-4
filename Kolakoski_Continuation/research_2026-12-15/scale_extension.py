#!/usr/bin/env python3
"""Additional orbits through 2^54 using one-height cut inversion."""
import argparse
from fractions import Fraction
from mmap import mmap, ACCESS_READ
from pathlib import Path
from subprocess import run

from verify_complexity import DATA, compare
from verify_coverage import integers
from verify_scales import CAP as OLD_CAP, RAW as OLD_HEADER

CAP = 1 << 54
FILE = DATA/"scale_extension.csv"
HEADER = ("x,Sx,ordinal,position,phase,image,next_ordinal,small_ordinal,"
          "small_start,small_image,small_phase,base_ordinal,base_start,base_phase,key")
RANK = "x,h,t,start,image,phase"
CUTS = "ordinal,height,checkpoint,position,phase"


class Book:
    """Look up the last cut <= the target in either column of the raw file."""
    def __init__(self, path):
        with path.open("rb") as f:
            self.raw = mmap(f.fileno(), 0, access=ACCESS_READ)
        h = self.raw.readline()
        assert h == b"height,ordinal,position,phase\n"
        self.first = len(h)

    def before(self, col, value):
        r = self.raw
        lo, hi = self.first, len(r)
        while True:
            middle = (lo+hi)//2
            p = r.rfind(b"\n", lo-1, middle)+1
            if p <= lo:
                r.seek(lo)
                v = tuple(map(int, r.readline().split(b",")))
                if r.tell() < hi:
                    mid = r.tell()
                    candidate = tuple(map(int, r.readline().split(b",")))
                    if candidate[col] <= value:
                        lo = mid
                        continue
                assert v[col] <= value
                return v
            r.seek(p)
            z = tuple(map(int, r.readline().split(b",")))
            if z[col] <= value:
                lo = p
            else:
                hi = p


def answers(binary, depth, mode, queries):
    args = [str(binary.resolve()), str(depth), "17"]
    if mode == CUTS:
        args.append("--cuts")
    records = sorted(set(queries))
    assert len(records) == len({row[0] for row in records})
    source = [mode] + [",".join(map(str, row)) for row in records]
    job = run(args, input="\n".join(source)+"\n", capture_output=True, text=True)
    print(job.stderr.strip(), flush=True)
    job.check_returncode()
    rows = job.stdout.splitlines()
    assert rows[0] == ("ordinal,height,position,key" if mode == CUTS else "x,Sx")
    reply = {}
    for line in rows[1:]:
        x, *values = map(int, line.split(","))
        reply[x] = tuple(values)
    assert sorted(reply) == [q[0] for q in records]
    return reply


def phase32(x, v):
    return v | ((1-x%2) << 32)


def build(wanted, books, binary, depth):
    first, second = books
    high = {x: second.before(2, x) for x in wanted}
    small = {}
    for _, t, x, v in high.values():
        h, a, b, y = first.before(2, t)
        top, t0, c, u = second.before(1, a)
        assert (h, top, t0, u % 2**31) == (30, 31, a, y)
        small[t] = (a, b, c, u)
    part = answers(binary, depth, RANK, ((t, 30, *small[t]) for t in small))
    levels = {t: second.before(1, r) for t, (r,) in part.items()}
    far = answers(binary, depth, CUTS, ((part[t][0], *levels[t]) for t in small))
    actual = {x: (x, h, t, z, far[part[t][0]][1], phase32(z, v))
              for x, (h, t, z, v) in high.items()}
    totals = answers(binary, depth, RANK, actual.values())
    out = []
    for x, (h, t, z, v) in high.items():
        r, = part[t]
        l, m, key = far[r]
        assert h == l == 31
        out.append((x, totals[x][0], t, z, v, m, r, *small[t], *levels[t][1:], key))
    return out


def old():
    return {x: y for x, y, *_ in integers(DATA/"scale_orbits.csv", OLD_HEADER)}


def missing(s):
    want = {y for y in s.values() if y <= CAP}
    for n, step in ((1, 2), (2, 3)):
        while n <= CAP:
            want.add(n)
            n *= step
    return sorted(want-set(s))


def generate(args, books):
    f = old()
    out = []
    while want := missing(f):
        assert all(OLD_CAP < x <= CAP for x in want)
        print("Extension batch", len(want), flush=True)
        extra = build(want, books, args.bin, args.depth)
        out.extend(extra)
        f.update((r[0], r[1]) for r in extra)
    return sorted(out)


def check(table, books=None, binary=None, depth=21):
    f = old()
    q1, q2, q3, want1, want2, want3 = set(), set(), set(), {}, {}, {}
    for x, y, t, z, v, m, r, a, b, c, u, i, j, k, key in table:
        assert OLD_CAP < x <= CAP and x not in f and x < y <= 2*x
        assert 0 < b <= t < z <= x and b < c <= r <= 2*t
        assert i <= r <= i+32768 and j <= m <= y
        assert v < 2**32 and v%2 == 0 and (v//2)%2 != t%2
        assert u < 2**32 and u%2 == 0 and u//2**31 != b%2
        assert 0 <= k < 2**32 and k%2 == 0 and k//2%2 != i%2
        # The low 31 bits of the new key already follow from the old phase.
        assert key == phase32(z, v)//2
        if books:
            first, second = books
            assert first.before(2, t) == (30, a, b, u % 2**31)
            assert second.before(1, a) == (31, a, c, u)
            assert second.before(2, x) == (31, t, z, v)
            assert second.before(1, r) == (31, i, j, k)
        q1.add((t, 30, a, b, c, u))
        q2.add((r, 31, i, j, k))
        q3.add((x, 31, t, z, m, phase32(z, v)))
        want1[t] = (r,)
        want2[r] = (31, m, key)
        want3[x] = (y,)
        f[x] = y
    assert sorted(f) == list(f) and not missing(f)
    if binary:
        for mode, queries, want in ((RANK, q1, want1), (CUTS, q2, want2), (RANK, q3, want3)):
            assert answers(binary, depth, mode, queries) == want
    previous = image = 0
    for x, y in f.items():
        assert x-previous <= y-image <= 2*(x-previous)
        previous, image = x, y
    assert 2*f[2*3**33]-3*(2*3**33) == 15_085_592
    assert f[CAP] == 27_021_597_772_227_242
    print("Added", len(table), "sums for a total of", len(f), "through", CAP)
    print("Endpoint discrepancy", 2*f[CAP]-3*CAP)
    used = set()
    for base, initial in ((2, 1), (3, 2)):
        n, total, worst = initial, 0, 0
        while n*base <= CAP:
            x, y = n, n*base
            obs = []
            while y <= CAP:
                used.update((x, y))
                obs.append(abs(Fraction(f[x], x)-Fraction(f[y], y)))
                x, y = f[x], f[y]
            total += len(obs)
            worst = max(worst, obs.index(max(obs)))
            n *= base
        print("base", base, "comparisons", total, "largest first maximizing index", worst)
    # Include the longer chain from each first seed.
    for x in (1, 2):
        while x <= CAP:
            used.add(x)
            x = f[x]
    assert set(f) == used
    return f


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--bin", type=Path)
    cli.add_argument("--cuts", nargs=2, type=Path)
    cli.add_argument("--depth", type=int, default=21)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    books = list(map(Book, args.cuts)) if args.cuts else None
    if args.write:
        assert books and args.bin
        table = generate(args, books)
        check(table, books)
        compare(FILE, HEADER, table, True)
    else:
        check(list(integers(FILE, HEADER)), books, args.bin, args.depth)


if __name__ == "__main__":
    main()
