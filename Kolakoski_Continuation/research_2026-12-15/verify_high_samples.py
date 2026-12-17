#!/usr/bin/env python3
"""Check four prefix counts, optional raw cuts and packed directory queries."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from pathlib import Path
from subprocess import run
from long_index import cuts

DATA = Path(__file__).resolve().parent/"data"
MARKS = (2*3**34, 2**56, 10**17, 2*3**35)
SHA = "56954bee0d157318490a914efdf20bf7486b735ebbe18a0d976edec6bc6b2573"


def read(file):
    with file.open() as f:
        return [tuple(x if k == "window" else int(x) for k, x in r.items())
                for r in csv.DictReader(f)]


def checks(anchors, samples):
    assert [s[0] for s in samples] == list(MARKS)
    for a, s in zip(anchors, samples, strict=True):
        n, j, i, t, x, phase, u, y, t1, x1, phase1, u1, y1, w, k, v = a
        assert s == (n, w, k, 2*w-3*n, 2*k-3*n, v)
        assert j == (1 if n == MARKS[0] else 3) and 0 <= i < 1113605
        assert x < n and n+32 <= x1 and y < w < y1
        assert t < u < 2*t and t1 < u1 < 2*t1
        assert t1-t <= u1-u <= 2*(t1-t) and x1-x <= y1-y <= 2*(x1-x)
        assert phase % 4 == 2*(1-t%2) and phase1 % 4 == 2*(1-t1%2)
        assert len(v) == 33 and set(v) == {"1", "2"}
        assert all(z not in v for z in ("111", "222", "12121", "21212"))
        assert w-k == int(v[0])-1
        assert abs(2*k-3*n)*32029 <= n
        print(n, "ones in K", 2*n-k, "twos", k-n, "excess", 2*k-3*n)
    assert samples[2][2] == 150000000022520652


def raw(anchors, files):
    need = {i: {} for i in range(1, 5)}
    for a in anchors:
        _, j, i, t, x, f, u, y, t1, x1, f1, u1, y1, *_ = a
        for m, r, z, b, p, q in ((i, t, x, f, u, y), (i+1, t1, x1, f1, u1, y1)):
            need[j][m] = (r, z, b)
            need[j+1][m] = (p, q, ((b >> 1) & ~1) | ((1-z%2) << 31))
    last = None
    for j, file in enumerate(files, 1):
        for i, record in enumerate(cuts(file)):
            if i == 0 and last is not None:
                assert record == last
            if i in need[j]:
                assert record == need[j].pop(i)
        assert i == 1113605 and not need[j]
        last = record
        print("pass", j, "endpoint", last)


def compare(anchors, binary, index, depth):
    assert sha256(index.read_bytes()).hexdigest() == SHA
    for klass in (False, True):
        q, expected = ["bounds"], ["digits "+str(159402716181288305+klass),
                                     "sum "+str(106268517595804416+klass)]
        for a in anchors:
            n, *_, w, k, window = a
            q.extend([f"sum {n}", f"digits {n-1+klass} 33"])
            expected.extend([str(k if klass else w), window])
        opts = ["--k"] if klass else []
        out = run([binary, *opts, "--data", index, "--depth", str(depth), "batch"],
                  input="\n".join(q)+"\n", capture_output=True, check=True, text=True)
        assert out.stdout.splitlines() == expected
        print("verified", "K" if klass else "W", "with dictionary depth", depth)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--raw", nargs=4, type=Path)
    p.add_argument("--binary", type=Path)
    p.add_argument("--index", type=Path, default=DATA/"word_index_four.bin")
    p.add_argument("--depth", type=int, default=22)
    a = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    rows = read(a.data/"high_anchors.csv")
    checks(rows, read(a.data/"high_samples.csv"))
    if a.raw:
        raw(rows, a.raw)
    if a.binary:
        compare(rows, a.binary, a.index, a.depth)


if __name__ == "__main__":
    main()
