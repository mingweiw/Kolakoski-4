#!/usr/bin/env python3
"""Independent checks for phase_flows.md and cut_cohomology.md."""
import argparse
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def literal(h, a, v):
    """Top color in bit zero. The seed is 0 for a one and 1 for a two."""
    w = [a+1]
    t = v
    for i in range(h):
        t ^= (len(w) % 2) << i
        c = (v >> i) & 1
        w = [1+(c ^ (j % 2)) for j, d in enumerate(w) for _ in range(d)]
    return t, len(w), 2*sum(w)-3*len(w)


def graph(h):
    n = 1 << h
    edges = [[None]*4 for _ in range(n)]
    for s in range(n):
        for a in range(2):
            t, length, d = literal(h, a, s)
            edges[s][a] = (t, length, d)
            assert edges[t][a+2] is None
            edges[t][a+2] = (s, length, -d)
    return edges


def cycles(through):
    with (DATA/"phase_cycles.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 42
    old = [1, 1]
    for j, row in enumerate(rows):
        h, back, a, b, s = map(int, list(row.values())[:5])
        assert (h, back) == (j//2, j%2)
        ratio = Fraction(a, b)
        assert b == ratio.denominator and 0 < ratio <= old[back]
        old[back] = ratio
        if back:
            assert old[0] <= old[1]
        start, total, delta = s, 0, 0
        m = (1 << h)-1
        seen = set()
        for c in row["walk"]:
            assert 0 <= s <= m and s not in seen
            seen.add(s)
            d = "12AB".index(c)
            assert d < 2+2*back
            # In reverse read the last used color at every level.
            flip = m if d >= 2 else 0
            t, length, value = literal(h, d%2, s ^ flip)
            s = t ^ flip
            total += length
            delta += value if d < 2 else -value
        assert s == start and Fraction(delta, total) == ratio
        if h <= through:
            if not back:
                edges = graph(h)
            # Synchronous relaxation with immutable previous iterate.
            u = [0]*len(edges)
            for _ in range(len(edges)):
                v = [max([u[s]]+[u[t]+b*d-a*l for t, l, d in r[:2+2*back]])
                     for s, r in enumerate(edges)]
                if v == u:
                    break
                u = v
            else:
                raise AssertionError((h, back, "positive cycle"))
    print(f"{len(rows)} literal cycle witnesses, independent potential bounds through {through}")


def circulations(g, bound):
    n = len(g)
    # Prescribe every non-tree edge and solve the tree from the leaves.
    queue = [0]
    tree = []
    for s in queue:
        for a in range(2):
            t = g[s][a][0]
            if t not in queue:
                queue.append(t)
                tree.append((s, t, 2*s+a))
    assert len(queue) == n
    extra = [(j//2, g[j//2][j%2][0], j) for j in range(2*n)
             if j not in {e for s, t, e in tree}]
    for values in product(range(bound+1), repeat=n+1):
        b = [0]*n
        x = [0]*(2*n)
        for (s, t, e), c in zip(extra, values):
            x[e] = c
            b[s] += c
            b[t] -= c
        for s, t, e in reversed(tree):
            if not 0 <= b[t] <= bound:
                break
            x[e] = b[t]
            b[s] += b[t]
        else:
            assert b[0] == 0
            yield tuple(x)


def lifts(h, bound):
    g = graph(h)
    n = len(g)
    found = set()
    all_lower = set(circulations(g, bound))
    for y in circulations(graph(h+1), bound):
        x = [0]*(2*n)
        for v in range(n):
            for a in range(2):
                e = 2*v+a
                x[e] += y[2*e]+y[2*e+1]
                x[2*g[v][a][0]+a] += y[2*e+1]
        if max(x) <= bound:
            assert tuple(x) in all_lower
            found.add(tuple(x))

    # Every nonnegative lift of entries bounded by b also has entries <= b.
    expect = set()
    for x in all_lower:
        D = [x[2*v]-x[2*r[3][0]+1] for v, r in enumerate(g)]
        y = [0]*(4*n)
        positive = True
        for v, r in enumerate(g):
            for a, sign in enumerate((1, -1)):
                w = r[a][0]
                e = 2*v+a
                positive &= x[e] <= x[2*r[3-a][0]+1-a]+x[2*w+1-a]
                y[2*e+1] = max(0, sign*D[w])
                y[2*e] = x[e]-y[2*e+1]-max(0, sign*D[v])
        assert (min(y) >= 0) == positive
        if positive:
            expect.add(x)
    assert found == expect
    return len(all_lower), len(found)


def centers():
    words = [[int(d) for d in s] for s in ("212", "11221", "12211")]
    for _ in range(3):
        assert len({len(w)%2 for w in words}) == 1
        words = [[1+j%2 for j, a in enumerate(w) for _ in range(a)] for w in words]
    assert ["".join(map(str, w)) for w in words] == [
        "12212112", "122112112122112", "122112122122112"]
    return [[c-1 for c in w] for w in words]


def odd_det(g, k, words):
    """Construct the signed word map on edge weights modulo two."""
    pivots = {}
    for v in range(len(g)):
        for r in range(k):
            for w in words[1:]:
                x = 0
                s, m = v, r
                for a in w:
                    x ^= 1 << (2*(s*k+m)+a)
                    s, d, _ = g[s][a]
                    m = (m+d) % k
                for a in reversed(words[0]):
                    s, d, _ = g[s][2+a]
                    m = (m-d) % k
                    x ^= 1 << (2*(s*k+m)+a)
                while x and x.bit_length() in pivots:
                    x ^= pivots[x.bit_length()]
                assert x
                pivots[x.bit_length()] = x
    assert len(pivots) == 2*k*len(g)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    totals = [lifts(h, b) for h, b in enumerate((6, 4, 2, 1))]
    print(f"Lift tests on {sum(a for a, _ in totals)} small integer flows, "
          f"{sum(b for _, b in totals)} liftable")
    words = centers()
    size = 10 if args.extended else 7
    for h in range(size+1):
        g = graph(h)
        for b in range(size+1-h):
            odd_det(g, 1 << b, words)
    print(f"Odd transfer determinants for {(size+1)*(size+2)//2} graphs, "
          f"largest order {2 << size}")
    cycles(12 if args.extended else 8)


if __name__ == "__main__":
    main()
