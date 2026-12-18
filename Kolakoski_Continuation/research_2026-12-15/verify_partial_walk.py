#!/usr/bin/env python3
"""Replay only the completed target groups in the two unfinished searches."""
from argparse import ArgumentParser
from pathlib import Path

from verify_walk_eight import ROOT, groups, rows


def main():
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    n, pairs = groups(rows(args.data/"walk_colors10_partial.csv"), 10, False,
                      args.extended, keys=False, limit=88)
    assert (n, pairs[n-1]) == (25, 24)
    n, pairs = groups(rows(args.data/"walk_padded11_partial.csv"), 11, True,
                      args.extended, limit=120)
    assert (n, pairs[n-1]) == (24, 4456)
    print("Checked 11 of 16 color groups and 15 of 32 padded groups.")


if __name__ == "__main__":
    main()
