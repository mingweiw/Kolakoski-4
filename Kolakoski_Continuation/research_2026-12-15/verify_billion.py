#!/usr/bin/env python3
"""Stream and compare independent constructions of the longest repeat in D_33."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, Popen

from first_repeat import DATA, Repetitions, rows
from verify_complexity import compare

POINTS = "height,ordinal,position,phase"
COLUMNS = "length,first,second,first_left,first_right,second_left,second_right,sha256"
SPECIAL = (10**9, 1091958409)


def preceding(path, targets):
    i = 0
    prior = None
    for r in rows(path):
        h, t, x, c = map(int, r.values())
        if prior is None:
            assert t == x == 0 and c == (2 << h)-2
        else:
            assert h == prior[0] and prior[1] < t and prior[2] < x
        while i < len(targets) and targets[i]-1 < x:
            assert prior and prior[2] <= targets[i]-1
            yield prior
            i += 1
        if i == len(targets):
            return
        prior = h, t, x, c
    raise AssertionError("checkpoint input ends early")


def run(args):
    table = Repetitions()
    r = table.table[-1]
    a, b = r.original, r.second
    assert r.h == 48 and r.last == SPECIAL[-1] and table.query(SPECIAL[0]) == r
    assert (a, b) == (3484264169199252, 5026978404986403)
    assert table.limit == 2*3**33 and table.longest(table.limit) == r.last
    for n in SPECIAL:
        assert table.longest(b+n-1) == n-1 and table.longest(b+n) == n
    pair, = (p for p in rows(DATA/"initial_pairs.csv") if int(p["h"]) == r.h)
    assert (r.source, r.copy) == (int(pair["t"]), int(pair["p"]))
    phase = int(pair["later"])
    l, u = int(pair["left"]), int(pair["gap"])
    assert int(pair["key"]) == phase+1 and not phase % 2 and not int(pair["letter"])
    assert l+u == r.last and int(pair["cut"])-l == a and int(pair["second"])-l == b

    checkpoints = DATA/"billion_cuts.csv"
    if args.cuts:
        pulled = [point for file in args.cuts for point in preceding(file, (a, b))]
        compare(checkpoints, POINTS, pulled, args.write)
    points = [tuple(map(int, row.values())) for row in rows(checkpoints)]
    assert len(points) in (2, 4)
    assert [p[0] for p in points] == [30, 30, 31, 31][:len(points)]
    for (h, j, x, c), p in zip(points, (a, b)*2):
        assert 30 <= h <= 31 and j % 32768 == 0
        assert 0 < p-x <= 32768*589623 and 0 <= c < (2 << h) and c % 2 == 0

    result = DATA/"billion_checks.csv"
    if not args.bin:
        assert not args.write
        checks = list(rows(result))
        assert tuple(int(z["length"]) for z in checks) == SPECIAL
        for z in checks:
            assert int(z["first"]) == a and int(z["second"]) == b
            assert z["first_left"] != z["second_left"]
            assert (z["first_right"] != z["second_right"]) == (int(z["length"]) == r.last)
            assert len(bytes.fromhex(z["sha256"])) == 32
        print("Billion-letter witness, cut coordinates and saved records agree")
        return

    with ExitStack() as stack:
        def stream(*args2):
            return stack.enter_context(Popen([str(args.bin.resolve()), *map(str, args2)],
                                             stdout=PIPE, stderr=PIPE))
        model = stream("gap", r.h, phase)
        copies = [stream("cut", *entry, p-1, p+r.last+1)
                  for entry, p in zip(points, (a, b)*2)]
        if args.output:
            output = stack.enter_context(args.output.open("xb"))
        left = [fp.stdout.read(1) for fp in copies]
        assert set(left) == {b"1", b"2"} and left[0] != left[1]
        assert len(points) == 2 or left[2:] == left[:2]
        answer = []
        digest, seen = sha256(), 0
        for stop in SPECIAL:
            while seen < stop:
                block = model.stdout.read(min(2**20, stop-seen))
                assert block and block.count(b"1")+block.count(b"2") == len(block)
                for fp in copies:
                    assert fp.stdout.read(len(block)) == block, seen
                if args.output:
                    output.write(block)
                digest.update(block)
                seen += len(block)
            if stop < r.last:
                right = [fp.stdout.peek(1)[:1] for fp in copies]
                assert len(set(right)) == 1 and right[0] in (b"1", b"2")
            else:
                right = [fp.stdout.read(1) for fp in copies]
                assert set(right) == {b"1", b"2"} and right[0] != right[1]
                assert len(points) == 2 or right[2:] == right[:2]
            answer.append((stop, a, b, int(left[0]), int(right[0]), int(left[1]), int(right[1]),
                           digest.hexdigest()))
            print(*answer[-1], flush=True)
        for fp in copies+[model]:
            assert not fp.stdout.read(1)
            log = fp.stderr.read()
            assert fp.wait() == 0, log
        assert tuple(map(int, log.split())) == (l, u)
        compare(result, COLUMNS, answer, args.write)
    print(f"All {r.last:,} digits identical on {len(copies)+1} streams. Both adjacent pairs differ.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cuts", type=Path, nargs="+", help="full checkpoint tables at height 30 and optionally 31")
    cli.add_argument("--bin", type=Path, help="use window_stream to perform the full comparison")
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--output", type=Path, help="also save an uncompressed copy (1.1 GB)")
    opt = cli.parse_args()
    if (opt.output or opt.write) and not opt.bin:
        cli.error("--output and --write require --bin")
    run(opt)
