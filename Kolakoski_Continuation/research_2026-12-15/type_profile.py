#!/usr/bin/env python3
"""Count complete oriented types separately and list every maximum witness."""
import argparse
import csv
from pathlib import Path

from verify import HERE, table

LOW = bytes(i & 15 for i in range(256))
HIGH = bytes(i >> 4 for i in range(256))


def blocks(f, packed):
    while part := f.read(4 * 1024**2):
        if not packed:
            yield part
            continue
        block = bytearray(2*len(part))
        block[0::2] = part.translate(LOW)
        block[1::2] = part.translate(HIGH)
        yield block


def tile(n, key):
    row = bytearray([1 + key % 2])
    for j in range(1, n + 1):
        color = 1 + ((key >> j) & 1)
        child = bytearray()
        for letter in row:
            child.append(color)
            if letter == 2:
                child.append(color)
            color = 3 - color
        row = child
    return row


def profile(path, row, out, witnesses):
    n, max_n = row["N"], row["max_n"]
    packed = path.suffix == ".nib"
    needle = bytes([max_n])
    high = []
    with path.open("rb") as f:
        nn, last, width = map(int, f.readline().split())
        assert (nn, last, width) == (n, row["tail_key"], row["tail"])
        start = f.tell()
        f.seek(start + (last//2 if packed else last))
        before = f.read(1)[0]
        if packed:
            before = (before >> (4*(last % 2))) & 15
        f.seek(start)
        base = 0
        hist = [0] * (max_n+1)
        for block in blocks(f, packed):
            for i in range(max_n+1):
                hist[i] += block.count(i)
            pos = block.find(needle)
            while pos >= 0:
                high.append(base+pos)
                pos = block.find(needle, pos+1)
            base += len(block)
    assert base == 2**(n+1) == sum(hist)
    assert sum(i * v for i, v in enumerate(hist)) == row["complete_driver"]
    assert len(high) == hist[max_n]
    if width and before + 1 == max_n:
        high.append(last)
    assert not width or before < max_n
    mass = 0
    for key in sorted(high):
        word = tile(n, key)
        stop = width if key == last and width else len(word)
        assert 0 < stop <= len(word)
        colors = "".join(str(1 + (key >> j & 1)) for j in range(1, n+1))
        witnesses.writerow([n, max_n, key, 1 + key % 2, colors, len(word), stop, 2*word.count(2)-len(word)])
        mass += stop
    assert mass == row["histogram"][-1]
    out.writerow([n, base, base - hist[0], last, before, width, max_n, len(high), mass,
                  " ".join(map(str, hist))])
    print(f"N = {n}, {len(high)} types supply {mass} maximum addresses", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--max", type=int, default=31)
    parser.add_argument("--packed-from", type=int, default=32,
                        help="first height stored as allN.nib by wide_counts")
    args = parser.parse_args()
    g = table(args.data / "global.csv")
    with (args.data / "types.csv").open("w", newline="") as f, \
         (args.data / "witnesses.csv").open("w", newline="") as w:
        out = csv.writer(f, lineterminator="\n")
        witnesses = csv.writer(w, lineterminator="\n")
        out.writerow(["N", "types", "present_complete", "tail_key", "complete_before_tail",
                      "tail", "max_n", "witness_types", "max_addresses", "complete_histogram"])
        witnesses.writerow(["N", "max_n", "key", "seed", "colors", "length", "offset_stop", "twos_minus_ones"])
        for n in range(2, args.max+1):
            suffix = ".nib" if n >= args.packed_from else ""
            profile(args.raw / f"all{n}{suffix}", g[n], out, witnesses)


if __name__ == "__main__":
    main()
