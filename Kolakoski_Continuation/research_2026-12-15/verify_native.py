#!/usr/bin/env python3
"""Cross-check the short-lag table on W and the displayed first witnesses."""
import argparse
import csv
from pathlib import Path

from verify_observations import word_and_integral

DATA = Path(__file__).resolve().parent / "data"


def direct_scan(w, count, depth):
    # Use the literal emitted run list. For speed remember its phase
    # update at small depth, with a separate cache for the two seeds.
    cache = {}
    p = (1,)*depth
    starts = {}
    counts = {}
    ring = []
    for i in range(count):
        key = (w[i], p)
        for d in range(2, min(i, 18)+1, 2):
            a, q = ring[-d]
            if a == w[i]:
                for h, (c, e) in enumerate(zip(p, q), 1):
                    if c != e:
                        break
                    starts.setdefault((d, h), i-d)
                    counts[d, h] = counts.get((d, h), 0) + 1
        ring.append(key)
        if len(ring) > 18:
            ring.pop(0)
        if key not in cache:
            bits = p
            row = bytearray([w[i]])
            out = []
            for b in bits:
                out.append(b ^ (len(row) & 1))
                buf = bytearray()
                for a in row:
                    buf.extend([b+1]*a)
                    b ^= 1
                row = buf
            cache[key] = tuple(out)
        p = cache[key]
    return starts, counts


def check_segment(text, bits, first, last, orbit=None):
    # Independently re-expand this one interval using byte strings.
    # At level j its length parity is the difference of phase bits j.
    assert text[0] == text[-1]
    current = bytes(int(c) for c in text[:-1])
    for i in range(bits + (orbit is not None)):
        if orbit is not None:
            level, left, right, length, a, b = orbit[i]
            assert i == level and right-left == length == len(current)
            assert current[0] == a == b
            if i == bits:
                break
            assert ((first >> i) & 1) == 1-left % 2
            assert ((last >> i) & 1) == 1-right % 2
            assert left <= orbit[i+1][1] <= 2*left
            assert right <= orbit[i+1][2] <= 2*right
            assert orbit[i+1][4] == 2-left % 2
            assert orbit[i+1][5] == 2-right % 2
        assert (len(current) & 1) == (((first ^ last) >> i) & 1)
        if i+1 == bits and orbit is None:
            break
        color = (first >> i) & 1
        # Decode runs in blocks of eight. No color change at a block cut.
        buffers = BLOCKS[color]
        stop = len(current) // 8 * 8
        emitted = bytearray()
        for j in range(0, stop, 8):
            emitted.extend(buffers[current[j:j+8]])
        for a in current[stop:]:
            emitted.extend([color+1]*a)
            color ^= 1
        current = bytes(emitted)


def make_blocks(start):
    table = {}
    for k in range(256):
        w = bytes(1+((k >> j) & 1) for j in range(8))
        table[w] = b"".join(bytes([1+(start ^ (i % 2))])*a for i, a in enumerate(w))
    return table


BLOCKS = [make_blocks(i) for i in range(2)]


def check(path, direct, depth):
    rows = {}
    with path.open() as f:
        for r in csv.DictReader(f):
            key = int(r["lag"]), int(r["h"])
            assert key not in rows
            rows[key] = r
    length = int(rows[2, 1]["driver_length"])
    max_h = max(h for d, h in rows)
    assert len(rows) == 9*max_h and length >= 32
    upto = min(length, direct)
    word, integral = word_and_integral(max(upto, 2**20))
    starts, counts = direct_scan(word, upto, depth)
    checked = set()
    for d in range(2, 19, 2):
        previous, prior_first = length, -1
        for h in range(1, max_h+1):
            r = rows[d, h]
            assert int(r["driver_length"]) == length
            n = int(r["pairs"])
            assert 0 <= n <= previous and n <= length-d
            previous = n
            if h <= depth:
                literal = counts.get((d, h), 0)
                assert literal <= n
                if upto == length:
                    assert n == literal
                if literal:
                    assert starts[d, h] == int(r["first_start"])
                elif n:
                    assert int(r["first_start"]) + d >= upto
            if not n:
                assert all(not r[t] for t in ("first_start", "bits_tested", "phase", "next_phase", "word"))
                continue
            j = int(r["first_start"])
            b, p, q = (int(r[f]) for f in ("bits_tested", "phase", "next_phase"))
            assert prior_first <= j < length-d and h <= b <= max_h
            assert p < 2**b and q < 2**b and (p ^ q) % 2**h == 0
            assert (p & 1) == 1-(j & 1)
            prior_first = j
            s = r["word"]
            assert len(s) == d+1 and s[0] == s[-1]
            if j+d < len(word):
                assert s == "".join(map(str, word[j:j+d+1]))
            for c, code in ((j, p), (j+d, q)):
                for i in range(b):
                    if c >= len(integral):
                        break
                    assert ((code >> i) & 1) == 1-(c % 2)
                    c = integral[c]
            witness = (s, b, p, q)
            if witness not in checked:
                check_segment(*witness)
                checked.add(witness)
    print(f"verified {len(checked)} different phase witnesses and first occurrences through"
          f" depth {depth} in {upto} source positions")
    if path.resolve() == (DATA / "native.csv").resolve():
        with (DATA / "native_witness.csv").open() as f:
            orbit = [tuple(map(int, r.values())) for r in csv.DictReader(f)]
        rec = rows[16, 33]
        assert len(orbit) == 34 and int(rec["pairs"]) == 1
        assert orbit[0][1] == int(rec["first_start"]) == 591396796
        assert orbit[-1][3] == 10215651 and orbit[-1][3] % 2
        check_segment(rec["word"], 33, int(rec["phase"]), int(rec["next_phase"]), orbit)
        print("standalone endpoint orbits agree with every phase bit and intervening length")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DATA / "native.csv")
    parser.add_argument("--direct", type=int, default=2**16)
    parser.add_argument("--depth", type=int, default=10)
    args = parser.parse_args()
    check(args.input, args.direct, args.depth)
