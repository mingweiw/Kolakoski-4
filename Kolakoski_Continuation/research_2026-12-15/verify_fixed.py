#!/usr/bin/env python3
"""Cross-check the short-lag certificates against unrestricted enumeration."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from fixed_stems import smooth, stems, signature
from verify_returns import expand, read_table

DATA = Path(__file__).resolve().parent / "data"


def phases(n, h):
    return tuple(1 + ((n >> j) & 1) for j in range(h))


def check_witness(stem, h, phase, direct):
    assert len(stem) == 16 and smooth(stem + stem[0])
    with (DATA / "lag16.csv").open() as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == h
    w = tuple(map(int, stem))
    previous = 0
    for j, r in enumerate(rows):
        level, length, entering, outgoing = map(int, r.values())
        assert level == j and not length % 2 and entering == outgoing == 1+((phase >> j) & 1)
        if j:
            assert previous + previous//3 <= length <= 2*previous - previous//3
        if j <= direct:
            assert length == len(w)
            w, _ = expand(w, (entering,))
        previous = length
    print(f"checked lag 16 through height {h}, including literal lengths through level {direct}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--returns", type=Path, default=DATA / "returns.csv")
    parser.add_argument("--direct", type=int, default=18)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("run without python -O")
    counts = read_table(args.returns)
    ordered = defaultdict(list)
    with (DATA / "fixed.csv").open() as f:
        for row in csv.DictReader(f):
            ordered[int(row["lag"])].append(row)
    max_d = max(ordered)
    assert set(ordered) == set(range(2, max_d+1, 2))
    classes = {signature(w): (w, size) for w, size in stems(max_d)}
    observed = {}
    cross = 0
    last = max(len(x) for x in ordered.values())-1
    for d, records in ordered.items():
        for j, row in enumerate(records):
            h, support, num, maximum, phase = (int(row[k]) for k in
                                               ("h", "support", "classes", "max_fixed", "phase"))
            stem = row["stem"]
            assert j == h and 0 <= maximum <= 2**h and 0 <= num <= support
            if h == 0:
                expected = [size for s, (_, size) in classes.items() if len(s) == d]
                assert (support, num, maximum) == (sum(expected), len(expected), 1)
            else:
                assert support <= prev_s and num <= prev_n and maximum <= 2*prev_max
                if (d, h) in counts:
                    item = counts[d, h]
                    assert item["support"] == support and item["max_fixed"] == maximum
                    cross += 1
            if not support:
                assert not maximum and not stem and len(records) == h+1
                break
            assert maximum and num and len(stem) == d and 0 <= phase < 2**h
            assert classes[signature(stem)][0] == stem
            depth = min(args.direct, h)
            p = phases(phase, depth)
            assert expand(tuple(map(int, stem)), p)[1] == p
            prev_s, prev_n, prev_max = support, num, maximum
            observed[d] = h
        assert h == last or support == 0
    print(f"fixed-phase rows agree with {cross} independent return rows")
    print("largest certified matching heights within the search", observed)
    r = ordered[16][-1]
    check_witness(r["stem"], int(r["h"]), int(r["phase"]), args.direct)


if __name__ == "__main__":
    main()
