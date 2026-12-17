#!/usr/bin/env python3
"""Stream the longest complementary pair in D_33 from direct and projected cuts."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, Popen

from first_repeat import DATA, Repetitions, rows
from verify_billion import POINTS, preceding
from verify_complexity import compare

COLUMNS = "length,first,second,left,right,sha256,complement_sha256"
OPPOSITE = bytes.maketrans(b"12", b"21")


def run(args):
    same = Repetitions(kind="odd").table[-1]
    bar = Repetitions(kind="complement")
    record = bar.table[-1]
    a, b, n = record.original, record.second, record.last
    assert same.h == 48 and record.h == 49
    assert (same.source, same.copy) == (record.source, record.copy)
    assert same.last == 1091958409 and (same.second-same.original) % 2
    assert n > 1600000000 and bar.longest(bar.limit) == n
    right = Repetitions("K", kind="complement").table[-1]
    assert (a+1, b+1, n) == (right.original, right.second, right.last)
    assert bar.longest(b+n-1) == n-1 and bar.longest(b+n) == n
    image = {int(r["x"]):int(r["Sx"]) for r in rows(DATA/"opposite_sums.csv")}
    for u, v in ((same.original, a), (same.second, b)):
        assert image[u]-1 == v and image[u+same.last]+1 == v+n
    pair, = (r for r in rows(DATA/"initial_pairs.csv") if int(r["h"]) == same.h)
    assert not int(pair["letter"])
    cut = int(pair["cut"])
    assert (int(pair["second"])-cut) % 2
    phase = int(pair["later"]) | ((1-cut % 2) << 49)
    checkpoints = DATA/"bar_cuts.csv"
    if args.cuts:
        pulled = [point for file in args.cuts for point in preceding(file, (a, b))]
        compare(checkpoints, POINTS, pulled, args.write)
    points = [tuple(map(int, row.values())) for row in rows(checkpoints)]
    assert [p[0] for p in points] == [31, 31, 33, 33]
    for (h, j, x, c), p in zip(points, (a, b)*2):
        assert j % 32768 == 0 and 0 < p-x <= 32768*2_000_000
        assert 0 <= c < (2 << h) and c % 2 == 0
    result = DATA/"bar_checks.csv"
    if not args.bin:
        assert not args.write
        test, = rows(result)
        assert tuple(map(int, tuple(test.values())[:3])) == (n, a, b)
        for key in ("sha256", "complement_sha256"):
            assert len(bytes.fromhex(test[key])) == 32
        for key in ("left", "right"):
            assert test[key] in ("1", "2")
        print(f"Coordinates, cut sums and saved complementary pair checks agree at length {n:,}")
        return
    with ExitStack() as stack:
        def stream(*args2):
            return stack.enter_context(Popen([str(args.bin.resolve()), *map(str, args2)],
                                             stdout=PIPE, stderr=PIPE))
        model = stream("gap", 49, phase)
        copies = [stream("cut", *entry, pos-1, pos+n+1)
                  for entry, pos in zip(points, (a, b)*2)]
        left = [fp.stdout.read(1) for fp in copies]
        assert len(set(left)) == 1 and left[0] in (b"1", b"2")
        hashes = sha256(), sha256()
        at = 0
        while at < n:
            wanted = min(2**20, n-at)
            block = model.stdout.read(wanted)
            assert len(block) == wanted and block.count(b"1")+block.count(b"2") == wanted
            other = block.translate(OPPOSITE)
            for i, fp in enumerate(copies):
                assert fp.stdout.read(wanted) == (other if i % 2 else block), at
            hashes[0].update(block)
            hashes[1].update(other)
            at += wanted
        end = [fp.stdout.read(1) for fp in copies]
        assert len(set(end)) == 1 and end[0] in (b"1", b"2")
        for fp in copies+[model]:
            assert not fp.stdout.read(1)
            log = fp.stderr.read()
            assert fp.wait() == 0, log
        assert sum(map(int, log.split())) == n
        check = (n, a, b, int(left[0]), int(end[0]), *(v.hexdigest() for v in hashes))
        compare(result, COLUMNS, [check], args.write)
        print(*check)
        print(f"All {n:,} positions verified on five streams, with equal flanking digits.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuts", type=Path, nargs=2, help="full checkpoints at heights 31 and 33")
    parser.add_argument("--bin", type=Path, help="window_stream executable for all five streams")
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args())
