#!/usr/bin/env python3
"""First equal, odd-shift or complementary pair, or inverse by prefix length."""
import argparse
from bisect import bisect_left
from pathlib import Path
from typing import NamedTuple

from verify_complexity import DATA, rows

COLUMNS = "word,first,last,original,second,h,source,copy"


class Record(NamedTuple):
    first: int
    last: int
    original: int
    second: int
    h: int
    source: int
    copy: int


class Repetitions:
    def __init__(self, word="W", directory=DATA, kind="equal", extended=False):
        if word not in ("W", "K"):
            raise ValueError("use W or K")
        table = {"equal":"first", "odd":"odd", "complement":"bar"}[kind]
        if extended:
            self.limit = int(next(rows(Path(directory)/"repeat_limit.csv"))["limit"])
            self.table = [Record(*map(int,tuple(r.values())[2:]))
                          for r in rows(Path(directory)/"higher_collisions.csv")
                          if (r["kind"],r["word"])==(kind,word)]
        else:
            self.limit = 2*3**int(next(rows(Path(directory)/"collision_checks.csv"))["base"])
            self.table = [Record(*map(int, tuple(r.values())[1:]))
                          for r in rows(Path(directory)/(table+"_collisions.csv")) if r["word"] == word]
        self.ends = [r.last for r in self.table]
        self.jumps = [r.first+r.second for r in self.table]
        assert self.ends and self.ends == sorted(set(self.ends))
        assert self.jumps == sorted(set(self.jumps)) and self.jumps[-1] <= self.limit

    def query(self, length):
        if not 1 <= length <= self.ends[-1]:
            raise ValueError(f"the exact table covers lengths 1 through {self.ends[-1]:,}")
        return self.table[bisect_left(self.ends, length)]

    def longest(self, prefix):
        if not 0 <= prefix <= self.limit:
            raise ValueError(f"the exact table covers prefix lengths 0 through {self.limit:,}")
        i = bisect_left(self.jumps, prefix+1)-1
        if i < 0:
            return 0
        r = self.table[i]
        return min(r.last, prefix-r.second)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    command = parser.add_mutually_exclusive_group(required=True)
    command.add_argument("length", type=int, nargs="?")
    command.add_argument("--prefix", type=int)
    parser.add_argument("--word", default="W", choices=("W", "K"))
    parser.add_argument("--kind", default="equal", choices=("equal", "odd", "complement"))
    parser.add_argument("--extended",action="store_true",help="include later records from high phases")
    args = parser.parse_args()
    table = Repetitions(args.word, kind=args.kind, extended=args.extended)
    label = {"equal":"repeated block", "odd":"block repeated at an odd shift",
             "complement":"complementary pair"}[args.kind]
    try:
        n = args.length
        if args.prefix is not None:
            n = table.longest(args.prefix)
            print(f"Longest {label} in {args.word}[:{args.prefix}] has length {n:,}.")
            if not n:
                return
        r = table.query(n)
    except ValueError as err:
        parser.error(str(err))
    a, b = r.original, r.second
    right = f"{args.word}[{b}:{b+n}]"
    if args.kind == "complement":
        right = f"complement({right})"
    print(f"{args.word}[{a}:{a+n}] = {right}.")
    print(f"First {label} of length {n:,} finishes at prefix length {b+n:,}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    main()
