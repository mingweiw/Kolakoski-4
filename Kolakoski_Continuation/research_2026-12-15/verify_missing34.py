#!/usr/bin/env python3
"""Check the saved forward key census and its projection by reversing a run."""
from functools import lru_cache
import gzip
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESERVED = (8589934591, 2405379293, 1202689646, 6501587185,
            1004993346, 4440592549, 6308427895, 6871771796)


@lru_cache(16384)
def before(after, height, digit):
    """Recover a phase by first undoing the color flip, then its digit copies."""
    if not height:
        assert after == 0
        return 0
    c = 1 - (after & 1)
    upper = after >> 1
    for _ in range(digit):
        upper = before(upper, height-1, c+1)
    return 2*upper+c


def main():
    assert __debug__
    digest = sha256()
    missing = set()
    prev = -1
    prefix = f"{2*3**34},32,".encode()
    with gzip.open(HERE/"data/missing34_forward.csv.gz", "rb") as f:
        head = next(f)
        assert head == b"sites,height,key\n"
        digest.update(head)
        for line in f:
            digest.update(line)
            assert line.startswith(prefix)
            key = int(line[len(prefix):])
            assert prev < key < 2**33
            missing.add(key)
            prev = key
    assert digest.hexdigest() == "6c30cb77a30d329adc380799f1929396598afe35505ae3319d220d9abdf9ec7b"
    assert len(missing) == 1060110 and missing.isdisjoint(RESERVED)
    pairs = [k >> 1 for k in missing if k % 2 == 0 and k+1 in missing]
    assert len(pairs) == 64
    for y in pairs:
        # If both first-child sources are absent, find the parent that
        # makes y as its second child. The run must have length two.
        d = y & 1
        first = 2*before(y >> 1, 31, d+1) + d
        assert 2*first+1 not in missing
    print(len(missing), "missing keys,", len(pairs), "pairs, all lower keys covered")


if __name__ == "__main__":
    main()
