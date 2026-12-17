#!/usr/bin/env python3
"""Follow every lag-16 match from a driver scan until its later endpoint leaves the scan."""
import argparse
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from early_cuts import Sums
from verify_complexity import DATA, compare, rows, extend

HEADER = "height,second,j,index,key,next,word"
BOUNDS = "base,first,known_bits,equal_through,first_odd_is_known,second_phase,word"


@lru_cache(None)
def short(seed, phase, height):
    if not height:
        return 1, 0
    color, rest = 1+(phase & 1), phase >> 1
    length, exit_bits = short(color, rest, height-1)
    if seed == 2:
        more, exit_bits = short(color, exit_bits, height-1)
        length += more
    return length, 2*exit_bits+2-color


def size(word, h, bits):
    # Pre-expand all but 14 levels literally. Carry the final 14 phases
    # through this short row, including the phase of the last color.
    while h > 14:
        word = extend(word, 1+(bits & 1))
        h -= 1
        bits >>= 1
    phase = bits & ((1 << h)-1)
    total = 0
    for c in word:
        length, phase = short(c, phase, h)
        total += length
    return total


def read(file):
    records = []
    for line in rows(file):
        assert ",".join(line) == HEADER
        h, b, j, p, k, s = map(int, list(line.values())[:6])
        records.append((h, b, j, p, k, s, line["word"]))
    return records


def process(data, literal):
    h, zero, j, stop, key, total, text = data[-1]
    assert not (zero or j or key or text) and stop < total < 2*stop
    events = defaultdict(list)
    for height, b, j, p, k, s, word in data[:-1]:
        assert height == h and 16 <= b <= p < stop and p < s <= total
        assert 0 <= k < 2 << h and (k >> 1 & 1) == 1-p%2
        assert (k >> 2 & 1) == 1-s%2
        block = events[b]
        assert j == len(block)
        if not j:
            assert p == b and len(word) == 17 and not set(word)-set("12")
            assert word[0] == word[16] == str(1+k%2)
        else:
            assert not word and block[-1][5] == p
            assert block[-1][4]//2 == k % (1 << h)
        block.append((h, b, j, p, k, s, word))
    if literal:
        assert total < 400000 and h <= 13
        raw = Sums()
        raw.cascade(stop, h+1)
        assert total == raw(stop)
        keys = [raw.key(p, h)[0] for p in range(stop)]
        assert [b for b in range(16, stop) if keys[b] == keys[b-16]] == sorted(events)
    found = []
    for b in sorted(events):
        path = events[b]
        assert path[-1][5] >= stop
        bits = path[0][4]//2
        for _, _, j, p, k, s, _ in path:
            if j:
                bits |= (k >> h) << (h+j-1)
            if literal:
                assert keys[p] == k and s == raw(p)
        known = h+len(path)-1
        assert bits < (1 << known)
        text = path[0][-1]
        word = bytes(map(int, text[:16]))
        if literal:
            assert word == raw.letters[b-16:b]
        # An odd intervening length at step i first separates the (i+1)-bit
        # lists. The last orientation never affects that length. If we reach
        # step known+1, the two penultimate choices have the same parity
        # because their lengths sum to three times the previous even one.
        for i in range(known+2):
            length = size(word, i, bits)
            if literal:
                assert length == raw.cascade(b, i)-raw.cascade(b-16, i) or i == known+1
                assert length % 2 == (raw.cascade(b, i)-raw.cascade(b-16, i)) % 2
            if length % 2:
                match, odd = i, 1
                break
        else:
            match, odd = known+2, 0
        assert match >= h
        found.append((h, b-16, known, match, odd, bits, text))
    print(f"{stop:,} driver letters, {len(events)} pairs at height {h}, {len(data)-1} orbit checks")
    if found:
        best = max(x[3] for x in found)
        print("Longest certified agreement", best, "at", min(x[1] for x in found if x[3] == best))
    return found


def run(args):
    source = DATA/"lag_orbits.csv"
    data = read(args.raw or source)
    output = process(data, args.literal)
    if args.sample:
        return
    assert data[-1][0] == 31
    direct = list(rows(DATA/"native.csv"))
    for h in range(31, 34):
        ref, = (r for r in direct if int(r["lag"]) == 16 and int(r["h"]) == h)
        matches = [a for _, a, _, m, *_ in output if a+16 < 2**30 and m >= h]
        assert len(matches) == int(ref["pairs"]) and matches[0] == int(ref["first_start"])
    if args.raw:
        compare(source, HEADER, data, args.write)
    compare(DATA/"lag_extensions.csv", BOUNDS, output, args.write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--literal", action="store_true")
    parser.add_argument("--sample", action="store_true")
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args())
