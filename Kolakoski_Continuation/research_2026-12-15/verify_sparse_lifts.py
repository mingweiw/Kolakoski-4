#!/usr/bin/env python3
"""Check sparse lifts by finite decoder actions with positive-word witnesses."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from verify_group import build, loop


def children(e, a, b):
    assert e in (0, 1) and (a-b) % 2 == 0
    r, s = (3*a-b)//2, (3*a+b)//2
    k = a % 2
    return (k, r, 3*r), (k, s, 3*k-3*r)


def lift(t, triple):
    if not t:
        return bytes([0])
    e = triple[0]
    x, y = [lift(t-1, z) for z in children(*triple)]
    out = bytearray(1 << t)
    out[::2] = bytes(2*a+e for a in x)
    out[1::2] = bytes(2*a+1-e for a in y)
    return bytes(out)


@lru_cache(None)
def active(t, e, a, b):
    if not (e or a or b):
        return 0
    if t == 0:
        return 1
    return sum(active(t-1, *u) for u in children(e, a, b))


def check(extended):
    n = 16 if extended else 6
    triples = [(e, a, b) for e, a, b in product(range(2), range(-n, n+1), range(-n, n+1))
               if (a-b) % 2 == 0]
    for t in range(1, 7):
        group = build(t, 1, 2)
        for x in triples:
            e, a, b = x
            g = lift(t, x)
            assert g[0] % 2 == e
            r, s = group[g]
            loop(t, a-r, b-s)
            previous = lift(t-1, x)
            assert previous == bytes(i % (1 << (t-1)) for i in g[:1 << (t-1)])
    print(6*len(triples), "coordinate lifts compared with positive decoder words")
    for x in triples:
        z = children(*children(*x)[0])[0]
        assert z[1:] == (0, 0) and children(*z) == ((0, 0, 0),)*2
    # Count strings avoiding 00 and compare the disjoint-pair bound.
    n0, n1 = 0, 1
    last = 18 if extended else 12
    for r in range(1, last+1):
        limit = 2*(n0+n1)
        assert F(limit, 2**r) <= F(3, 4)**((r-1)//2)
        z = max(active(r, *x) for x in triples)
        assert z <= limit
        n0, n1 = n1, n0+n1
    print("depth", last, "largest active count in sample", z, "bound", limit)
    active.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    check(parser.parse_args().extended)
