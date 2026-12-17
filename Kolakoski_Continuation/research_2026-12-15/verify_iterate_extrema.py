#!/usr/bin/env python3
"""Compare repeated-cut extrema with literal words and independent endpoints."""
import argparse
import csv
from array import array
from itertools import accumulate
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
HEADER = "height,driver_limit,t,n,image,error,minimum,first_min,maximum,first_max"


def read(path):
    with path.open() as f:
        assert next(f).rstrip() == HEADER
        rows = [tuple(map(int, r)) for r in csv.reader(f)]
    return rows


def literal(h, driver, maximum=None):
    # n is a source length, and S^j(n) the index after j integrations.
    # Build the run sequence from the beginning without using any cut table.
    w = bytearray(b"\x02\x02")
    run = 1
    def enough(length):
        nonlocal run
        while len(w) < length:
            w.extend(bytes([2-(run & 1)])*w[run])
            run += 1
    lengths = [driver]
    for _ in range(h):
        if maximum and lengths[-1] > maximum:
            lengths.append(maximum+1)
        else:
            enough(lengths[-1])
            lengths.append(sum(w[:lengths[-1]]))
    cap = lengths[-1]
    if maximum:
        cap = min(cap, maximum)
    enough(cap)
    sums = array("I", accumulate(w[:cap], initial=0))
    result = []
    images = array("I", range(cap+1))
    for t in range(1, h+1):
        low = high = xmin = xmax = 0
        x = 1
        y = 2
        m = 3**t
        last = 0
        for n in range(1, min(lengths[h-t]+1, len(images))):
            z = images[n]
            if z > cap or sums[z] > cap:
                break
            z = images[n] = sums[z]
            last = n
            d = (z << t)-m*n
            if d < low:
                low = d
                xmin = n
            if d > high:
                high = d
                xmax = n
            if n in (x, y, lengths[h-t]):
                result.append((h, driver, t, n, z, d, low, xmin, high, xmax))
                if n == x:
                    x *= 2
                if n == y:
                    y *= 3
        # Later integrations cannot shorten a prefix.
        del images[last+1:]
    return result


def raw_csv(rows):
    return [HEADER]+[",".join(map(str, row)) for row in rows]


def check(rows, cap, other=None):
    h, driver = rows[0][:2]
    assert 1 <= h <= 25 and 0 < driver <= 1 << 36
    assert len({r[:2] for r in rows}) == 1
    assert rows == sorted(rows, key=lambda r:r[2:4])
    assert len(set(r[2:4] for r in rows)) == len(rows)
    f = {0: 0}
    with (DATA/"scale_orbits.csv").open() as src:
        for r in csv.DictReader(src):
            f[int(r["x"])] = int(r["Sx"])
    if driver in f:
        endpoints = [driver]
        for _ in range(h):
            endpoints.append(f[endpoints[-1]])
    else:
        raise ValueError("The replay driver should be a power of two")
    known = {}
    for r in csv.DictReader((DATA/"prefix.csv").read_text().splitlines()):
        lo, xl, hi, xh = (int(r[k]) for k in ("min_sum", "first_min", "max_sum", "first_max"))
        if not known:
            low = high = xmin = xmax = 0
        if lo < low:
            low = lo
            xmin = xl
        if hi > high:
            high = hi
            xmax = xh
        known[int(r["end"])] = (low, xmin, high, xmax)
    count = corners = 0
    witness = {}
    for t in range(1, h+1):
        end = endpoints[h-t]
        clocks = {end}
        for base, first in [(2, 1), (3, 2)]:
            x = first
            while x <= end:
                clocks.add(x)
                x *= base
        subset = [r for r in rows if r[2] == t]
        assert [r[3] for r in subset] == sorted(clocks)
        assert subset[-1][4] == endpoints[h]
        low = high = xmin = xmax = old_end = 0
        for _, _, _, n, y, z, lo, xl, hi, xh in subset:
            assert (y << t)-n*3**t == z and lo <= z <= hi
            assert lo <= low and high <= hi
            assert (xl == xmin if lo == low else old_end < xl <= n)
            assert (xh == xmax if hi == high else old_end < xh <= n)
            for i, d in [(xl, lo), (xh, hi)]:
                s, rem = divmod(3**t*i+d, 1 << t)
                assert rem == 0 and i <= s <= y and s <= (i << t)
                assert witness.setdefault((t, i), s) == s
            low, xmin, high, xmax, old_end = lo, xl, hi, xh, n
            if t == 1 and n in known:
                assert (lo, xl, hi, xh) == known[n]
                corners += 1
            x = n
            for _ in range(t):
                if x not in f:
                    break
                x = f[x]
            else:
                assert x == y
                count += 1
    assert count == len(rows)
    print("Independent endpoints", count, "one-step ranges", corners, "distinct witnesses", len(witness))
    direct = literal(h, driver, cap)
    assert direct == [r for r in rows if r[4] <= cap]
    print("Literal inclusive extrema and first positions", len(direct), "through output", cap)
    if other is not None:
        by_pos = {r[2:4]:r[4:] for r in rows}
        common = [r for r in other if r[2:4] in by_pos]
        assert common and all(by_pos[r[2:4]] == r[4:] for r in common)
        print("Identical values with different traversal", len(common))
    return witness


def queries(witness, binary, depth):
    f = {0:0}
    with (DATA/"scale_orbits.csv").open() as src:
        for r in csv.DictReader(src):
            f[int(r["x"])] = int(r["Sx"])
    rows = list(witness)
    used = 0
    for j in range(max(t for t, x in rows)):
        positions = sorted({p for t, x in rows if j < t for p in [x] if p not in f})
        if positions:
            cmd = [str(binary.resolve()), "--data", str(DATA/"word_index.bin"),
                   "--depth", str(depth), "batch"]
            raw = "".join(f"sum {p}\n" for p in positions)
            out = subprocess.run(cmd, input=raw, text=True, capture_output=True, check=True).stdout
            answer = [int(v) for v in out.splitlines()]
            assert len(answer) == len(positions)
            f.update(zip(positions, answer))
            used += len(positions)
        rows = [(t, f[x] if j<t else x) for t, x in rows]
        print("Pass", j+1, "new sums", len(positions), flush=True)
    assert [x for _, x in rows] == list(witness.values())
    print("All witness values reproduced with", used, "extra indexed sums")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--path", type=Path, default=DATA/"iterate_extrema.csv")
    ap.add_argument("--also", type=Path)
    ap.add_argument("--extended", action="store_true")
    ap.add_argument("--binary", type=Path)
    ap.add_argument("--depth", type=int, default=21)
    args = ap.parse_args()
    witnesses = check(read(args.path), 10**7 if args.extended else 200000,
                      read(args.also) if args.also else None)
    if args.binary:
        queries(witnesses, args.binary, args.depth)
