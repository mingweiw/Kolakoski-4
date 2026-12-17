#!/usr/bin/env python3
"""Verify actual tile length, overlap and prefix signs used in speed.md."""
import argparse
import csv
from itertools import product
from pathlib import Path

from verify_observations import word_and_integral
from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"
OUTPUT = ("N,signs,negative,equal,positive,nonpositive_x1e12,overlap_x1e12,"
          "square_ratio_x1e12,paired_k,min_pair_ratio_x1e12,largest_chain_discrepancy")
SCALE = 10**12


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def literal(n, counts, data, summed):
    endpoints = list(range(counts[0]+1))
    for j in range(n):
        endpoints = [summed[k] for k in endpoints]
        assert endpoints[-1] == counts[j+1]
    words = [expand((a,), p)[0] for a in (1, 2) for p in product((1, 2), repeat=n)]
    lengths = [b-a for a, b in zip(endpoints, endpoints[1:])]
    total = sum(lengths)
    t = len(lengths)
    results = (total, t, max(map(len, words)),
               max(abs(2*w.count(2)-len(w)) for w in words),
               sum(x*x for x in lengths), sum(min(t*x, total) for x in lengths),
               sum(x for x in lengths if 2*x*t < total),
               sum(x for x in lengths if x*t > 2*total))
    assert results == data, (n, results, data)


def check(path, limit):
    g = {int(r["N"]): r for r in rows(DATA / "global.csv")}
    p = {(int(r["N"]), int(r["h"])): r for r in rows(DATA / "paired.csv")}
    tiles = {int(r["h"]): r for r in rows(DATA / "tile_bounds.csv")}
    lengths = {}
    for r in rows(path):
        n, *data = map(int, r.values())
        assert n == len(lengths)+2
        lengths[n] = tuple(data)
    assert limit <= 14
    end = max(lengths)
    _, summed = word_and_integral(2*3**min(end, limit))
    lines = [OUTPUT]
    for n, data in lengths.items():
        mass, t, longest, peak, squares, overlap, small, large = data
        assert t == int(g[n]["complete_driver"])
        assert mass+int(g[n]["tail"]) == 2*3**n
        if n in tiles:
            assert longest == int(tiles[n]["max_length"])
            assert peak == int(tiles[n]["max_excess"])
        else:
            assert n-1 in tiles
            assert longest <= 2*int(tiles[n-1]["max_length"])
            assert peak <= 2*int(tiles[n-1]["max_excess"])
        assert mass <= longest*t and 0 < overlap <= mass*t
        assert mass**2 <= squares*t and squares <= longest*mass
        assert 0 <= small <= mass-large <= mass
        # Cauchy on the centered lengths bounds the total variation.
        assert 4*(mass*t-overlap)**2 <= (t*squares-mass**2)*t*t
        counts = [int(p[n, k]["tiles"]) for k in range(n, 0, -1)]+[mass]
        assert counts[0] == t and int(p[n, 1]["sites"]) == mass
        assert all(i < j <= 2*i for i, j in zip(counts, counts[1:]))
        if n <= limit:
            literal(n, counts, data, summed)
        diff = [2*j-3*i for i, j in zip(counts, counts[1:])]
        signs = "".join("-" if x < 0 else "+" if x > 0 else "=" for x in diff)
        k = max(1, n-5)
        lowest = int(p[n, k]["min_count"])
        line = [n, signs, signs.count("-"), signs.count("="), signs.count("+"),
                SCALE*(n-signs.count("+"))//n, SCALE*overlap//(t*mass),
                (SCALE*t*squares+mass**2-1)//mass**2, k,
                SCALE*lowest//(2*3**(n-k)), max(map(abs, diff))]
        lines.append(",".join(map(str, line)))
    print(f"checked growth and length statistics through N={end}, literal through {min(end,limit)}")
    print(lines[-1])
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--direct", type=int, default=10)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--lengths", type=Path, default=DATA / "lengths.csv")
    args = cli.parse_args()
    result = check(args.lengths, args.direct)
    target = DATA / "speed.csv"
    if args.write:
        target.write_text(result)
    else:
        assert target.read_text() == result
