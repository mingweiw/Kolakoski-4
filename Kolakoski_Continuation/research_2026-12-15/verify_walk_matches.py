#!/usr/bin/env python3
"""Match statistics by following ordinary phases and literally integrating rays."""
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from pathlib import Path
from verify_walk_phases import pred

HERE = Path(__file__).resolve().parent


def step(points, inverse):
    """Map (phase, digit) pairs to all the sites of the shifted tile."""
    out = []
    for z, d in points:
        c = (z & 1) + 1
        v = z >> 1
        out.append((inverse[2-c][v], 3-c))
        if d == 2:
            out.append((v, c))
    return out


def collisions(weights):
    return sum(w*w for w in weights.values())


def direct(n, m, inv):
    # For each starting phase the path law on final phases follows from
    # two inverse permutations, without resolving the path positions.
    # Independently count each arrival on a literal sequence of sites.
    sites = tiles = squares = diagonal = distinct = pairs = best = largest = 0
    for z in range(1 << (n+m)):
        phases = {z: 1}
        points = [(z, 2)]
        one = [(z, 1)]
        weights = [1]
        for h in range(n+m-1, m-1, -1):
            invh = inv[h]
            a = Counter()
            for state, w in phases.items():
                a[state >> 1] += w
                a[invh[1-(state & 1)][state >> 1]] += w
            phases = a
            one = step(one, invh)
            children = step(points, invh)
            v = [0]*(len(children)+1)
            k = 0
            for (p, d), w in zip(points, weights):
                v[k] += w
                v[k+1] += w
                k += d
            if points[-1][1] == 1:
                children.append((points[-1][0] >> 1, 1+(points[-1][0] & 1)))
            else:
                assert v.pop() == 0
            points, weights = children, v
            assert len(points) == len(weights)
        two = [(z, 2)]
        for h in range(n+m-1, m-1, -1):
            two = step(two, inv[h])
        assert points[:len(one)] == one and points[:len(two)] == two
        tally = Counter()
        for (p, _), w in zip(points, weights):
            tally[p] += w
        assert tally == phases
        assert sum(weights) == 2**n
        largest = max(largest, max(Counter(x for x, d in points).values()))
        diag = sum(w*w for w in weights)
        delta = collisions(phases)-diag
        distinct += delta
        best = max(best, delta)
        diagonal += diag
        sites += len(points)
        for tile in (one, two):
            tiles += len(tile)
            squares += len(tile)**2
            pairs += collisions(Counter(x for x, d in tile))-len(tile)
    assert all(v % 2**m == 0 for v in (sites, tiles, squares, diagonal))
    return [n, m, sites >> m, tiles >> m, squares >> m, diagonal >> m,
            distinct, pairs, best, largest]


def check(rows, last, delta):
    inv = {h: pred(h) for h in range(1, 2*last+delta)}
    a = [1, 4, 20]
    for n, row in enumerate(rows, 1):
        m = n+delta
        if n > 2:
            a.append(9*a[-1]-21*a[-2]+12*a[-3])
        _, _, s, l, q, b, d, u, mx, g = row
        assert row[:2] == [n, m]
        assert l == 2*3**n and s == l-2**n and b == a[n]
        assert q*2**(n+1) >= l*l and q <= l*2**n
        assert 0 <= d <= mx*2**(m+n) and 0 <= mx <= 4**n-2**n
        assert (b << m)+d <= 2**(3*n+m)
        assert 0 <= u <= min(2*d, (q-l) << m, (g-1)*l << m)
        assert d % 4 == u % 4 == mx % 2 == 0 and 1 <= g <= 2**n
        if n <= last:
            assert direct(n, m, inv) == row, n
    print("verified", len(rows), "rows, independent integrations through", last,
          "using", sum(2**(2*j+delta) for j in range(1, last+1)), "color lists")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE/"data"/"walk_matches.csv")
    p.add_argument("--extended", action="store_true")
    p.add_argument("--delta", type=int, default=0)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    with args.data.open() as f:
        rows = [[int(x) for x in row.values()] for row in DictReader(f)]
    assert rows and 0 <= args.delta <= 4
    if args.data == HERE/"data"/"walk_matches.csv":
        assert len(rows) == 13
    check(rows, min(len(rows), 7 if args.extended else 5), args.delta)


if __name__ == "__main__":
    main()
