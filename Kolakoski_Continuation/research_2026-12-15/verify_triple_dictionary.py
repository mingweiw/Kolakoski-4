#!/usr/bin/env python3
"""Check the three-color formula by literal expansion and optional raw cut tests."""
from argparse import ArgumentParser
from csv import DictReader
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from long_index import cuts
from early_cuts import Sums

DATA = Path(__file__).resolve().parent/"data"


def plain(h, key):
    w = bytes([1+(key & 1)])
    phase = 0
    for j in range(1,h+1):
        c = (key >> j) & 1
        phase |= (c ^ (len(w) & 1)) << j
        out = bytearray()
        for d in w:
            out.append(c+1)
            if d == 2:
                out.append(c+1)
            c ^= 1
        w = out
    return len(w), phase


def literal(stop):
    for h in range(3,stop+1):
        step = 1 << (h-2)
        total = 0
        for i in range(step):
            row = [plain(h,i+j*step) for j in range(8)]
            length, phase = row[0]
            e = (phase >> (h-1)) & 1
            z = row[2][0]-length
            d, rem = divmod(row[1][0]-row[2][0],3)
            assert rem == 0
            for j, (n,f) in enumerate(row):
                a, b = j & 1, (j>>1) & 1
                assert n == length + (a^b)*z + 3*a*(d+b*e)
                assert f == phase ^ (j*step) ^ ((a*e)<<h)
                total += n
        assert total == 2*3**h
    print("All eight final orientations matched literal expansion through",stop)


def compare(binary):
    sums = Sums()
    h = 13
    for start, stride in [(1101,13),(10004,67),(21091,93)]:
        end = sums(start)
        points = [*range(start,end,stride),end]

        def records(marks):
            for t in marks:
                p,x = sums.key(t,h)
                yield t,x,p & ~1

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root/"base.csv"
            with source.open("w") as out:
                print("height,ordinal,position,phase",file=out)
                for t,x,p in records(points):
                    print(h,t,x,p,sep=",",file=out)
            files = [root/"first.bin",root/"second.bin"]
            expected = []
            for _ in files:
                points = list(map(sums,points))
                expected.append(list(records(points)))
            for depth in range(10,14):
                run([binary,"--compact",str(h),str(depth),source,*files],check=True)
                for path,want in zip(files,expected,strict=True):
                    assert list(cuts(path)) == want
        print("Both passes agree at every cut from", start, "to", end)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path)
    p.add_argument("--extended",action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    literal(13 if args.extended else 10)
    with (DATA/"triple_dictionary.csv").open() as f:
        rows = [tuple(map(int,r.values())) for r in DictReader(f)]
    assert [r[0] for r in rows[:11]] == list(range(10,21))
    assert len(set(r[0] for r in rows)) == len(rows)
    for h,count,total,largest in rows:
        assert 10<=h<=31 and count<=total<=count*largest
        if h<=20:
            assert total == 2*3**h and count == 2**(h+1)
        else:
            assert count == 262144
    if args.binary:
        compare(args.binary.resolve())


if __name__ == "__main__":
    main()
