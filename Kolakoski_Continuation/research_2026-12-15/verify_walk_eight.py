#!/usr/bin/env python3
"""Check key coverage by integrating the actual letters and tracking cut positions."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import subprocess

from verify_complexity import extend
from verify_padded import rows, lift
from verify_walk_reach import observed

ROOT = Path(__file__).resolve().parent / "data"


@lru_cache(64)
def actual(k, n, f, padded, keys=True):
    w, p = b"", 0
    for t in range(n):
        c = 1+((f >> t) & 1)
        w, p = lift(w, p, c)
        if not padded:
            w = w[:-1]
            assert p == len(w)
    out = [d-1 for d in w]
    if not padded:
        out.append(c-1 if n else 0)
    positions = range(len(out))
    if not keys:
        out = [0]*len(out)
    for j in range(int(keys), k):
        c = 1+((f >> (n+j-int(keys))) & 1)
        for i, q in enumerate(positions):
            out[i] |= ((c-1) ^ ((q-p) & 1)) << j
        if j < k-1:
            starts = []
            prev, total = 0, 0
            for q in positions:
                total += w.count(2, prev, q)
                starts.append(q+total)
                prev = q
            positions = starts
            w, p = lift(w, p, c, padded=False)
    return frozenset(out)


def targets(k, low):
    return {t for t in range(1 << k) if low <= t % (1 << (k-3)) < low+8}


def groups(records, k, padded, extended=True, keys=True, limit=None):
    by = defaultdict(list)
    for r in records:
        low, block, height, *rest = r
        assert height == k and block == 8
        by[low].append(rest)
    end = (1 << (k-3)) if limit is None else limit
    assert 0 < end <= 1 << (k-3) and end % 8 == 0
    assert list(by) == list(range(0, end, 8))
    total = Counter()
    for low, part in by.items():
        goal = targets(k, low)
        assert len(goal) == 64
        for j, (n, size, bad, count, reached, f, t) in enumerate(part):
            assert n == j+int(keys) and size == 1 << (k+j)
            assert 0 <= bad <= size and 0 <= reached <= 64 and f < size//8
            assert bad % 8 == count % 8 == 0 and bad <= count <= bad*(64-reached)
            assert (bad == 0) == (j+1 == len(part)) == (reached == 64)
            if j:
                prev = part[j-1]
                assert bad <= 2*prev[2] and count <= 2*prev[3] and reached >= prev[4]
            if extended or n <= 12 or j >= len(part)-2:
                missing = goal-actual(k, n, f, padded, keys)
                assert len(missing) == 64-reached and min(missing, default=0) == t
            total[n] += count
    n = max(total)
    assert total[n] == 0 and total[n-1] > 0
    print("Padded" if padded else "Two sides", "keys" if keys else "colors", k,
          "first full step" if limit is None else f"groups [0,{end}) first full step",
          n, "previous missing pairs", total[n-1], flush=True)
    return n, total


def lengths(k):
    a, b = [b""], [b"\1", b"\2"]
    hist = Counter({0: 1})
    for j in range(k-1):
        a = [extend(w,c,True) for w in a for c in (1,2)]
        b = [extend(w,c,True) for w in b for c in (1,2)]
        hist.update(map(len,a))
    length = min(map(len, a))+1
    words = {w[i:i+length] for w in b for i in range(len(w)-length+1)}
    # Second differences of the full complexity are the numbers of
    # strong bispecial words. Higher generations start beyond length-2.
    expected = 1+length+sum(max(0,length-1-n)*r for n,r in hist.items())
    assert len(words) == expected
    return length, expected


def native(binary, k, mode):
    args = [binary.resolve(), str(k), mode, "0", str(1 << (k-3))]
    return [tuple(map(int, r.split(","))) for r in
            subprocess.check_output(args, text=True).splitlines()[1:]]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=ROOT)
    ap.add_argument("--extended", action="store_true")
    ap.add_argument("--binary", type=Path)
    opts = ap.parse_args()
    assert __debug__
    for k in range(1, 5):
        for n in range(1, 5):
            for f in range(1 << (k+n-1)):
                assert actual(k, n, f, False) == observed(k, n, f, True)
    # For the smallest keys use no phase permutations or tables.
    for k, n in enumerate((1, 2, 4, 7, 10), 1):
        if k > 4 and not opts.extended:
            continue
        if n > 1:
            assert any(len(actual(k,n-1,f,True)) < 2**k for f in range(2**(k+n-2)))
        assert all(len(actual(k,n,f,True)) == 2**k for f in range(2**(k+n-1)))
    by = defaultdict(list)
    for r in rows(opts.data/"walk_padded.csv"):
        by[r[2]].append(r)
    assert list(by) == [6, 7, 8, 9, 10]
    maxima = {r[0]: r[3] for r in rows(opts.data/"single_levels.csv")}
    maxima.update({r[4]: r[6] for r in rows(opts.data/"padded_max.csv")})
    for k, part in by.items():
        n, missing = groups(part, k, True, opts.extended)
        assert n == {6:13, 7:16, 8:18, 9:20, 10:22}[k]
        assert missing[n-1] == {6:672, 7:112, 8:912, 9:2640, 10:6624}[k]
        length, number = lengths(k)
        print("Length", length, "words", number, "interval", maxima[k+n-1]-1)
        if k == 10:
            assert (length,number) == (133,30266)
    n, total = groups(rows(opts.data/"walk_key_parts10.csv"), 10, False, opts.extended)
    assert (n, total[24]) == (25, 24)
    if opts.binary:
        assert native(opts.binary, 6, "padded") == by[6]
        for mode, name in (("keys","walk_keys"), ("colors","walk_reach")):
            got = native(opts.binary, 6, mode)
            assert [r[2:] for r in got] == [r for r in rows(opts.data/(name+".csv")) if r[0] == 6]
    # Exhaust small padded groups through the requested number of moves.
    for low, block, k, n, size, bad, count, reached, f, t in by[6]:
        if n > (7 if opts.extended else 4):
            break
        hist = Counter(len(actual(k, n, i, True)) for i in range(size))
        assert size-hist[64] == bad and min(hist) == reached
        assert sum((64-v)*a for v,a in hist.items()) == count


if __name__ == "__main__":
    main()
