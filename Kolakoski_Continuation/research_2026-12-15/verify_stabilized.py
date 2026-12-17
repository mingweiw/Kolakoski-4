#!/usr/bin/env python3
"""Finite ingredients of stabilized.md for the full Kolakoski shift."""
import argparse
from collections import Counter
from math import gcd

from verify_symmetry import CENTERS, centralizer, components, covering, literal


# Signed powers of Y and the involution F (encoded by 0). No other
# group relation is needed for the symbolic calculation.
def reduce_word(letters):
    out = []
    for x in letters:
        if not out or bool(x) != bool(out[-1]):
            out.append(x)
        elif x:
            y = out.pop() + x
            if y:
                out.append(y)
        else:
            out.pop()
    return tuple(out)


def inverse(word):
    return tuple(-d for d in word[::-1])


def decode(u):
    return tuple(d for a in u for d in (int(a), 0))


def section(word, address):
    """Return the image prefix and the reduced section word."""
    image = ''
    for i in address:
        color = int(i)
        letters = []
        for x in word:
            if x == 0:
                color = 3 - color
            elif x > 0:
                letters.extend((color, 0) * x)
            else:
                letters.extend((0, -color) * -x)
        image += str(color)
        word = reduce_word(letters)
    return image, word


def cyclic(word):
    w = reduce_word(word)
    while len(w) > 1 and bool(w[0]) == bool(w[-1]):
        w = reduce_word(w[1:] + w[:1])
    return w


# Order 111,121,112,122 because the first color is the low bit.
ROWS = (("111", 10, 11), ("121", 8, 7), ("112", 11, 10), ("122", 7, 8))


def symbolic():
    base, p, q = (decode(w) for w in CENTERS)
    p, q = reduce_word(p + inverse(base)), reduce_word(q + inverse(base))
    r = reduce_word(p + inverse(q))
    for prefix, e, f in ROWS:
        a, u = section(p, prefix)
        b, v = section(q, prefix)
        c, w = section(r, prefix)
        assert a == b == c == prefix
        assert u.count(0) % 2 == v.count(0) % 2 == 1
        assert (sum(u), sum(v), cyclic(w)) == (e, f, (e-f,))
        print(prefix, "sums", e, f, "cyclic section of R", cyclic(w))
    # h=(Y Z^-1 Y)^2 with Z=FYF.
    h = (1, 0, -1, 0, 1) * 2
    assert section(h, '1') == ('1', ())
    assert section(h, '2') == ('2', (3, 0, 3, 0))
    d = centralizer()
    z = [p for p in d if all(p[q[i]] == q[p[i]] for q in d for i in range(8))]
    assert set(z) == {tuple(x ^ b for x in range(8)) for b in (0, 4)}


def cycle_counts(graph, word):
    p = list(range(len(graph)))
    for i in word:
        p = [graph[x][int(i)-1] for x in p]
    assert sorted(p) == list(range(len(p)))
    unseen, result = set(p), Counter()
    while unseen:
        first = x = unseen.pop()
        d = 1
        while p[x] != first:
            x = p[x]
            unseen.remove(x)
            d += 1
        result[d] += 1
    return dict(sorted(result.items()))


def distinguish(extended):
    for n, i, expect in [
        (13, 0, ({8: 40, 16: 40, 32: 2}, {8: 48, 16: 36, 32: 2})),
        (11, 1, ({2: 16, 4: 24, 8: 12, 16: 2}, {2: 16, 4: 40, 8: 4, 16: 2})),
    ]:
        graphs = components(n, extended)
        got = (cycle_counts(graphs[i], "112122"), cycle_counts(graphs[i+2], "221211"))
        assert got == expect
        print("Level", n, ROWS[i][0], "vs", ROWS[i+2][0], got)


def lifted_checks(n):
    """Check closed displacements independently, using literal center expansions."""
    for i, graph in enumerate(components(n, False)):
        def lengths(x):
            return [literal(u, 8*x + 2*i, n)[1] for u in CENTERS]

        v = [lengths(x) for x in range(len(graph))]
        c = [[v[x][j+1] - v[y][0] for j, y in enumerate(g)] for x, g in enumerate(graph)]
        _, a, b = ROWS[i]
        assert tuple(map(sum, zip(*c))) == tuple(2 * t * 3**(n-4) for t in (a, b))
        pred = {g[1]: x for x, g in enumerate(graph)}
        unknown = set(range(len(graph)))
        while unknown:
            start = x = unknown.pop()
            total = 0
            while True:
                y = pred[graph[x][0]]
                total += c[x][0] - c[y][1]
                if y == start:
                    break
                unknown.remove(y)
                x = y
            assert total * (a-b) > 0

        # gcd of the displacements around closed walks via a spanning tree.
        tree, pending, d = {0: 0}, [0], 0
        for x in pending:
            for j, y in enumerate(graph[x]):
                new = tree[x] + c[x][j]
                if y not in tree:
                    tree[y] = new
                    pending.append(y)
                d = gcd(d, new-tree[y])
        assert d % 2 == 1 and len(tree) == len(graph)
        for k in (2, 3, 4, 6, 9, 10):
            rest = {(x, r) for x in range(len(graph)) for r in range(k)}
            sizes = []
            while rest:
                q = [rest.pop()]
                for x, r in q:
                    for j, y in enumerate(graph[x]):
                        dest = (y, (r-c[x][j]) % k)
                        if dest in rest:
                            rest.remove(dest)
                            q.append(dest)
                sizes.append(len(q))
            g = gcd(k, d)
            assert sizes == [len(graph) * (k//g)] * g


def check(extended):
    symbolic()
    covering()
    distinguish(extended)
    m = 12 if extended else 8
    for n in range(5, m+1):
        lifted_checks(n)
    print(f"Signed alternating cycles and six covers per component checked to level {m}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    check(parser.parse_args().extended)
