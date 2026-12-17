#!/usr/bin/env python3
"""Exact least positive shift of an early Kolakoski block. Positions start at zero."""
import argparse
import gzip
from bisect import bisect_left, bisect_right
from pathlib import Path
from typing import NamedTuple

DATA = Path(__file__).resolve().parent/"data"
WIDTH = 1024
HEADER = ("h,t,left,right,cut,next_digit,shift_digit,next_phase,shift_phase")


class Result(NamedTuple):
    shift: int
    height: int
    driver: int
    length: int
    later: int


class Returns:
    def __init__(self, path=DATA):
        self.levels = []
        with gzip.open(path/"near_returns.csv.gz", "rt") as inp:
            assert next(inp).strip() == HEADER
            for line in inp:
                h, t, *row = map(int, line.split(","))
                if h == len(self.levels):
                    self.levels.append(([], [], []))
                left, right, records = self.levels[h]
                assert len(left) == t
                left.append(row[0])
                right.append(row[1])
                records.append(row[2:])
        assert all(len(l) == len(r) == WIDTH+1 for l, r, _ in self.levels)
        with (path/"near_scope.csv").open() as f:
            next(f)
            table = [tuple(map(int, l.split(","))) for l in f]
        assert len(table) == len(self.levels)
        self.cap = table[-1][-1]
        self.ratio = min(t[-2] for t in table)

    def query(self, start, length, word="W"):
        if start < 0 or length < 1 or word not in ("W", "K"):
            raise ValueError("choose W or K, a nonnegative starting index and a positive length")
        if length > self.cap or start > self.ratio*length:
            raise ValueError(f"the guaranteed domain is length <= {self.cap}, start <= {self.ratio}*length")
        if word == "K":
            if start == 0:
                if length <= 2:
                    return Result(2+length, -1, -1, length, -1)
                length -= 1
            else:
                start -= 1
        y = start+length
        for h, (left, right, rows) in enumerate(self.levels):
            t = bisect_right(left, start)-1
            if t >= WIDTH:
                continue
            u = bisect_left(right, y)
            if u-t > 1:
                continue
            assert 0 <= t < WIDTH and u-t in (0, 1)
            _, p, z, r, w = rows[t]
            if u == t:
                assert h > 0 and t > 0 and w > 0
                return Result(w, h, t, 0, r)
            assert z > 0
            return Result(z, h, t, 1, p)
        raise AssertionError("no terminal interval in the guaranteed domain")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("start", type=int)
    cli.add_argument("length", type=int)
    cli.add_argument("--word", choices=("W", "K"), default="W")
    args = cli.parse_args()
    try:
        result = Returns().query(args.start, args.length, args.word)
    except ValueError as err:
        cli.error(str(err))
    z = result.shift
    a, b = args.start, args.start+args.length
    print(f"{args.word}[{a}:{b}] first occurs again at [{a+z}:{b+z}], shift {z:,}.")
    if result.height >= 0:
        what = "letter" if result.length else "gap"
        print(f"At height {result.height} the terminal {what} at {result.driver} "
              f"first matches at driver index {result.later}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    main()
