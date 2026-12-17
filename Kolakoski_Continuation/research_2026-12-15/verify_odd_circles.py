#!/usr/bin/env python3
"""Check odd circles and the initial match with K under iterated integration."""
import argparse
import csv
from itertools import groupby
from math import isqrt
from pathlib import Path
import subprocess as sp

DATA = Path(__file__).resolve().parent / "data"
HEADER = "t,match,sum,next_K,next_periodic"


def rows(name, header):
    with (DATA/(name+".csv")).open() as f:
        assert next(f).strip() == header
        return [tuple(map(int, line.split(","))) for line in f]


def integrate(w, first=1):
    a = bytearray()
    c = first
    for x in w:
        a.append(c)
        if x == 2:
            a.append(c)
        c = 3-c
    return a


def signed_ones(w):
    sign = 1
    total = 0
    for x in w:
        if x == 1:
            total += sign
        else:
            sign = -sign
    return total


def matches(binary, depth):
    command = [binary, "--depth", str(depth), "--data", DATA/"word_index.bin", "--k", "batch"]
    with sp.Popen(command, text=True, stdin=sp.PIPE, stdout=sp.PIPE) as p:
        def get(q):
            print(q, file=p.stdin, flush=True)
            return int(p.stdout.readline())
        m = 1
        t = 0
        while m <= 2**54:
            s, k = get(f"sum {m}"), get(f"digits {m} 1")
            yield t, m, s, k, 3-k
            m = s+1
            t += 1
        p.stdin.close()
        assert p.wait() == 0


def counts(stop, circles):
    # At each odd step read the entire circular word in complete runs,
    # and independently traverse from the seed in the other direction.
    assert len(circles) > stop
    previous = None
    for i, (j, n, a, d) in enumerate(circles):
        assert i == j and 1 <= n <= a <= 2*n and n % 2 == a % 2 == 1
        assert d == 2*a-3*n
        if j:
            assert n == 3*circles[j-1][2]
            # Sign sum over the ones, negatives when an odd number of
            # twos precedes the one. The twos come in reflected pairs.
            ones = 2*circles[j-1][1]-circles[j-1][2]
            assert abs(d) <= ones and (d-ones) % 4 == 0
        if j > stop:
            continue
        if j:
            assert d == signed_ones(previous)
            w = integrate(integrate(previous*2))
        else:
            w = bytearray([1])
        assert len(w) == n and sum(w) == a and w[0] == 1 and w[1:] == w[:0:-1]
        previous = w
        v = w
        for _ in range(2*j):
            assert v[0] != v[-1]
            v = bytearray(sum(1 for _ in row) for _, row in groupby(v))
            assert len(v) % 2 == 0 and max(v) <= 2
        assert v == bytearray([1])*(1 << j)
    print(f"{len(circles)} length and discrepancy rows, literal through j={stop}.")


def inspect_matches(record, stop):
    # Compare separately against K built by advancing a run-length pointer.
    assert record[0] == (0, 1, 1, 2, 1) and record[-1][2]+1 > 2**54
    k = bytearray([1, 2, 2])
    p = 2
    for i, (t, m, s, a, b) in enumerate(record):
        assert i == t and m <= 2**54 and m <= s <= 2*m
        assert sorted([a, b]) == [1, 2]
        if i:
            _, prev, last, x, _ = record[i-1]
            color = 1+prev % 2
            assert m == last+1 and a == (color if x == 2 else 3-color)
        if t > stop:
            continue
        while len(k) <= m:
            k += bytes([1+p % 2])*k[p]
            p += 1
        assert k[m] == a and sum(k[:m]) == s
        # Only an even number of copies may be passed to the next
        # integral without complementing the second output.
        z = bytearray([1])
        for _ in range(t):
            if len(z) % 2:
                z *= 2
            z = integrate(z)
        extended = z*((m+1+len(z)-1)//len(z))
        assert extended[:m] == k[:m] and extended[m] == b

    with (DATA/"types.csv").open() as f:
        hi = list(csv.DictReader(f))[-1]
    with (DATA/"global.csv").open() as f:
        raw = list(csv.DictReader(f))[-1]
    assert raw["N"] == hi["N"] == "33"
    size, seen = int(raw["complete_driver"]), int(hi["present_complete"])
    assert seen == 10859669901 and size < 2**34 and record[58][1] > 2**35
    assert 1+isqrt((seen-1)//4) == 52105
    print(f"{len(record)} match rows, literal through t={stop}. Rotation bound 52105 from j=29.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extended", action="store_true")
    ap.add_argument("--binary", type=Path, help="replay all sums and next digits using word_index")
    ap.add_argument("--depth", type=int, default=19)
    ap.add_argument("--write", type=Path, help="write a fresh match table from the binary")
    opt = ap.parse_args()
    if opt.write:
        if not opt.binary:
            ap.error("--write requires --binary")
        with opt.write.open("w") as f:
            print(HEADER, file=f)
            for row in matches(opt.binary, opt.depth):
                print(*row, sep=",", file=f, flush=True)
        return
    counts(10 if opt.extended else 7, rows("odd_circles", "j,length,sum,excess"))
    table = rows("odd_matches", HEADER)
    inspect_matches(table, 17 if opt.extended else 13)
    if opt.binary:
        assert list(matches(opt.binary, opt.depth)) == table
        print("All initial matches checked against word_index.")


if __name__ == "__main__":
    main()
