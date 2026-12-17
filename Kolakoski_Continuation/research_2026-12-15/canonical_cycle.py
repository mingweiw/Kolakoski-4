#!/usr/bin/env python3
"""Generate a shortest circular word with canonical frequencies through a given length.

The output has one newline after the digits. Windows wrap at that newline.
Use --info to inspect the output size before requesting a large word.
"""
import argparse
from array import array
import csv
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parent/"data"


def thresholds():
    yield 0, 1
    with (DATA/"strong_levels.csv").open() as f:
        for row in csv.DictReader(f):
            yield int(row["j"])+1, int(row["minimum"])+1


def depth_for(length):
    if length < 1:
        raise ValueError("length must be positive")
    for h, end in thresholds():
        if length <= end:
            return h, end
    raise ValueError(f"the stored minimum-length table ends at window size {end}")


def actions(h):
    """Entry i uses digit 1+i. The low bit of the phase acts first."""
    a = b = [0]
    for _ in range(h):
        x = array("Q")
        y = array("Q")
        for i in range(len(a)):
            x.extend((1+2*a[i], 2*b[i]))
            y.extend((1+2*a[a[i]], 2*b[b[i]]))
        a, b = x, y
    return a, b


def seeds(h, other=False):
    a, b = actions(h)
    used = bytearray(1 << h)
    tour = bytearray()
    path = array("Q")
    u = 0
    while True:
        if used[u] != 2:
            bit = used[u] ^ other
            used[u] += 1
            path.append(2*u+bit)
            u = (a, b)[bit][u]
        elif path:
            edge = path.pop()
            u = edge//2
            tour.append(1+edge%2)
        else:
            break
    assert u == 0 and len(tour) == 2 << h
    tour.reverse()
    return tour


def expand(driver):
    """Integrate a finite row in one pass, beginning with color 1."""
    color = 1
    for width in driver:
        yield color
        if width == 2:
            yield color
        color = 3-color


def circle(h, other=False):
    stream = seeds(h, other)
    for _ in range(h):
        stream = expand(stream)
    return stream


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("length", type=int, help="required window size")
    parser.add_argument("--info", action="store_true", help="only report the size and range")
    parser.add_argument("--other", action="store_true", help="try digit 2 first in the tour")
    args = parser.parse_args()
    try:
        h, end = depth_for(args.length)
    except ValueError as e:
        parser.error(str(e))
    size = 2*3**h
    if args.info:
        print(f"Height {h}. Exact through length {end:,}. "
              f"One period has {size:,} digits from {2 << h:,} tile types.")
        return
    count = 0
    block = bytearray()
    for digit in circle(h, args.other):
        block.append(48+digit)
        count += 1
        if len(block) == 65536:
            sys.stdout.buffer.write(block)
            block.clear()
    assert count == size
    block.append(10)
    sys.stdout.buffer.write(block)


if __name__ == "__main__":
    main()
