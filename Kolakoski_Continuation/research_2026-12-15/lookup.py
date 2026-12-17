#!/usr/bin/env python3
"""Look up the least prefix containing every smooth word of length n, or invert the table."""
import argparse
import csv
import gzip
import hashlib
from bisect import bisect_left
from pathlib import Path
from typing import NamedTuple

from appearance import RECORD
from verify_complexity import DATA
from verify_coverage import identify, realize


class Entry(NamedTuple):
    word: str
    first: int
    last: int
    start: int
    height: int
    phase: int
    seed: int
    x: int
    ordinal: int
    position: int
    margin: int
    right: int

    def digits(self, n):
        """One ASCII witness whose first occurrence starts at self.start."""
        assert self.first <= n <= self.last
        if n-self.first > self.right:
            raise ValueError(f"the record starts at length {self.first}, but the stored "
                             f"code alone supplies letters only to length {self.first+self.right}")
        v, gap = realize(self.height, self.phase, self.seed, True, True)
        left = gap-self.margin-self.x
        assert self.first+self.right == len(v)-left and left >= 0
        w = v[left:left+n]
        assert len(w) == n
        assert identify(w) == (self.height, self.phase, self.seed, self.margin+self.x)
        return w.translate(bytes.maketrans(b"\1\2", b"12"))


def read(path):
    table = {"W": [], "K": []}
    with path.open() as f:
        assert f.readline().strip() == RECORD
        for name, *fields in csv.reader(f):
            e = Entry(name, *map(int, fields))
            out = table[name]
            assert e.first == 1+(out[-1].last if out else 0)
            assert e.first <= e.last and e.start > (out[-1].start if out else -1)
            assert e.start == e.position+(name == "K")-e.margin-e.x
            out.append(e)
    assert table["W"][-1].last == table["K"][-1].last
    return table


def entry(table, n):
    if not 1 <= n <= table[-1].last:
        raise ValueError(f"length must lie between 1 and {table[-1].last:,}")
    return table[bisect_left(table, n, key=lambda e: e.last)]


def first_missing(table, m):
    if m < 0:
        raise ValueError("prefix length cannot be negative")
    i = bisect_left(table, m+1, key=lambda e: e.last+e.start)
    if i == len(table):
        return None
    e = table[i]
    return max(e.first, m+1-e.start)


def write_digits(digits, path):
    # The digest is of the ASCII digits only, without line breaks.
    if path.suffix == ".gz":
        with gzip.GzipFile(str(path), "wb", mtime=0) as f:
            f.write(digits)
    else:
        path.write_bytes(digits)
    print(f"Saved {len(digits):,} digits in {path}")
    print(f"SHA-256 {hashlib.sha256(digits).hexdigest()}")


def query(args):
    t = read(args.data/"appearance.csv")
    if args.save and (len(args.word) != 1 or len(args.length) > 1):
        raise ValueError("--save needs a single query and --word W or --word K")
    if args.length and args.prefix is not None:
        raise ValueError("choose lengths or --prefix")
    if not args.length and args.prefix is None:
        raise ValueError("specify a length or use --prefix")
    for word in args.word:
        a = t[word]
        values = args.length
        if args.prefix is not None:
            n = first_missing(a, args.prefix)
            if n is None:
                if args.save:
                    raise ValueError("no missing witness within the table")
                print(f"{word} already covers every length through {a[-1].last:,}. "
                      "Larger lengths are outside this table.")
                continue
            print(f"{word} first misses a smooth word at length {n:,} "
                  f"in the first {args.prefix:,} digits.")
            values = [n]
        for n in values:
            e = entry(a, n)
            print(f"T_{word}({n:,}) = {e.start+n:,}    last first occurrence "
                  f"{word}[{e.start:,} : {e.start+n:,}]")
            if args.save:
                write_digits(e.digits(n), args.save)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("remove -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("length", type=int, nargs="*")
    p.add_argument("--word", choices=("W", "K", "WK"), default="WK")
    p.add_argument("--prefix", type=int, help="least missing length in this many digits")
    p.add_argument("--save", type=Path, help="write ASCII digits of a last-arriving word (.gz optional)")
    p.add_argument("--data", type=Path, default=DATA)
    try:
        query(p.parse_args())
    except ValueError as exc:
        p.error(str(exc))
