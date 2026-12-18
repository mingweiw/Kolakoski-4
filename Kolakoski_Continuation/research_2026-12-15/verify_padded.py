#!/usr/bin/env python3
"""Check the pruning thresholds and expand the record words literally."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path

from verify_complexity import extend

DATA = Path(__file__).resolve().parent / "data"
SECOND = bytes.maketrans(b"\x01\x02", b"\x03\x04")


def integrate(w, c, padded):
    """Write out the alternating runs, using a byte code for each pair."""
    z = bytearray(w)
    z[2-c::2] = w[2-c::2].translate(SECOND)
    out = bytes(z).replace(b"\x02", b"\x01\x01").replace(
        b"\x03", b"\x02").replace(b"\x04", b"\x02\x02")
    if padded:
        out = bytes([3-c])+out+bytes([3-c if len(w) % 2 else c])
    return out


def lift(w, p, c, padded=True):
    # p is the ordinary marked cut, c the color at that cut.
    y = integrate(w, 3-c if p % 2 else c, padded)
    return y, p+w.count(2, 0, p)+int(padded)


def witness(h, split, key, f):
    s = bytes([1+(key & 1)])
    assert 0 <= key < 2**(split+1) and 0 <= f < 2**max(0, h-split-1)
    for j in range(1, split+1):
        c = 1+((key >> j) & 1)
        z = integrate(s, c, True)
        assert z == extend(s, c, True)
        s = z
    p = 0
    for j in range(h-split):
        s, p = lift(s, p, 1+((f >> j) & 1))
    return len(s)


def rows(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as stream:
        next(stream)
        for r in csv.reader(stream):
            yield tuple(map(int, r))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--extended", action="store_true")
    args = ap.parse_args()
    root = args.data
    assert __debug__
    with (root/"slope_summary.csv").open() as f:
        charges = [(int(r["q"]), int(r["interval_error_xq"])) for r in csv.DictReader(f)]
    assert charges == [(240, 23971), (8192, 25151710)]
    known = {r[0]: r[3] for name in ("single_levels", "single31")
             for r in rows(root/(name+".csv"))}
    tests = {}
    for split, name in ((11, "padded_max"), (12, "padded_second")):
        stream = list(rows(root/(name+".csv")))
        assert [r[4] for r in stream] == list(range(split, 35))
        count = 2**split
        for row in stream:
            pair, sign, b, target, h, examined, best, ties, cutoff, kept, key, f = row
            assert (pair, sign, b, target) == (0, 1, split, 34)
            assert examined == 2*count and 0 < ties <= kept <= examined
            assert cutoff <= best and kept % 2 == ties % 2 == 0
            count = kept
            if h <= 31:
                assert best == known[h]
            for x, keep in ((cutoff, True), (cutoff-1, False)):
                a, g = x, best
                for _ in range(h, target):
                    d = min((a+charge)//q for q, charge in charges)
                    a = (3*a+d)//2+2
                    g = (3*g+1)//2+2
                    if not keep:
                        assert a < g
                assert (a >= g) == keep
            if args.extended or h <= 20 or h == 34:
                assert witness(h, b, key, f) == best
            saved = best, ties, cutoff, kept
            if h in tests:
                assert tests[h] == saved
            tests[h] = saved
    assert [tests[h][0] for h in (32, 33, 34)] == [2541343, 3812152, 5718308]
    if args.extended:
        hist = Counter()
        for name in ("single_hist", "single31_hist"):
            for h, n, size in rows(root/(name+".csv.gz")):
                if h in tests and n >= tests[h][2]:
                    hist[h] += size
                    if n == tests[h][0]:
                        assert size == tests[h][1]
        assert all(hist[h] == tests[h][3] for h in range(11, 32))
        print("Retained counts agree with full histograms through height 31.")
    print("Two splits, thresholds, witnesses, height 34", tests[34])


if __name__ == "__main__":
    main()
