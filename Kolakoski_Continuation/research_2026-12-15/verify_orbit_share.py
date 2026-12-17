#!/usr/bin/env python3
"""Finite checks on the one-fifth theorem and extremal subgroups."""
import argparse
from collections import deque
from fractions import Fraction as F
from itertools import product

from verify_group import build, decoder, sections


def local_checks():
    count = 0
    for c, d in product(range(1, 8, 2), repeat=2):
        # At a D with two P children, eliminate both B's by opposition.
        u = -c * pow(d, -1, 8) % 8
        assert u in (1, 3, 5, 7)
        is_s = (1+u) % 4 == 0
        for r, s in product(range(32), repeat=2):
            if (c*r + d*s) % 8:
                continue
            a, b = (r+s) * pow(3, -1, 32) % 32, (s-r) % 32
            if is_s:
                assert a % 4 == 0 and (b % 4 == 2) == (r % 2 == 1)
                if (a-b) % 8 == 0 and (a | b) % 4 == 0:
                    assert b % 8 == 0
            else:
                assert b % 4 == 0 and (a % 4 == 2) == (r % 2 == 1)
            count += 1
    pairs = set()
    bits = set()
    for r, s in product(range(0, 64, 2), repeat=2):
        a, b = (r+s)*43 % 64, (s-r) % 64
        assert (a-b) % 4 == 0
        for t in range(1, 7):
            assert ((a-b) % (1 << t) == (a+b) % (1 << t) == 0) == (
                (2*r) % (1 << t) == (2*s) % (1 << t) == 0)
        assert ((a-b)//4 % 2, (a+b)//4 % 2) == (s//2 % 2, r//2 % 2)
        bits.add(((a-b) % 8, (a+b) % 8))
        pairs.add((a % 8, b % 8))
        count += 1
    assert len(bits) == 4 and len(pairs) == 8
    # Minimum L, minimum parent weight, maximum average child weight.
    cases = [
        (F(5, 32), 0, F(1, 6)),
        (F(1, 12), F(1, 12), F(1, 6)),
        (F(1, 12), F(1, 24), F(9, 64)),
        (0, F(9, 64), F(1, 6)),
        (F(1, 8), F(1, 24), F(1, 6)),
        (0, F(1, 12), (F(1, 6)+F(1, 24))/2),
        (0, 0, (F(1, 24)+F(1, 96))/2),
        (F(1, 48), 0, F(1, 24)),
        (0, F(1, 96), F(1, 24)),
    ]
    margins = [cost+w+F(1, 30)-goal for cost, w, goal in cases]
    assert min(margins) > 0
    for v in range(31):
        # Bound the numerical tail by summing t/2^(t+1).
        for offset in (0, 1):
            cut = 97
            partial = sum(F(max(0, (t+offset)//2-v), 2**(t+1))
                          for t in range(1, cut))
            exact = F(1+offset, 3*4**v)
            assert partial <= exact <= partial+F(cut+1, 2**cut)
    print(count, "residue cases,", len(cases), "inequalities, minimum slack", min(margins))
    return min(margins)


def after(*perms):
    x = perms[0]
    for y in perms[1:]:
        x = x.translate(y.ljust(256, b"\0"))
    return x


def inverse(g):
    x = bytearray(len(g))
    for i, j in enumerate(g):
        x[j] = i
    return bytes(x)


def conjugator(h):
    if h == 0:
        return bytes([0])
    y = after(decoder(h, 2, 1, 2), inverse(decoder(h, 1, 1, 2)))
    flip = bytes(i ^ 1 for i in range(1 << h))
    x = after(y, flip, inverse(y))
    assert inverse(x) == x
    return x


def node(x, y, e=0):
    z = bytearray(2*len(x))
    z[::2] = bytes(2*v+e for v in x)
    z[1::2] = bytes(2*v+1-e for v in y)
    return bytes(z)


def is_group(values):
    # Generate by adjoining an outsider until all are reached.
    identity = bytes(range(len(next(iter(values)))))
    seen = {identity}
    generators = []
    for x in values:
        if x in seen:
            continue
        queue = deque(seen)
        generators.append(x)
        while queue:
            y = queue.popleft()
            for g in generators:
                z = after(y, g)
                assert z in values
                if z not in seen:
                    queue.append(z)
                    seen.add(z)
    assert seen == set(values)


def images(previous, t):
    # Values are P:A, S:B, U:0, V:A at their effective precisions.
    oldp, olds, oldu, oldv = previous
    p, s, u, v = {}, {}, {}, {}
    x = conjugator(t)
    h = t+1
    q, r = 1 << (h//2), 1 << ((h+1)//2)
    for i, a in oldp.items():
        for j, b in oldp.items():
            if (a+b) % (1 << (t//2)) == 0:
                s[node(i, j)] = -2*a % r
            if a == b:
                v[node(i, after(x, j, x))] = 2*a*pow(3, -1, r) % r
    z = next(i for i, a in oldp.items() if (3*a-1) % (1 << (t//2)) == 0)
    w = node(x, after(x, z), 1)
    swaps = {after(i, w): (a+pow(9, -1, r)) % r for i, a in v.items()}
    assert not set(swaps).intersection(v)
    v.update(swaps)
    for i, a in olds.items():
        for j, b in olds.items():
            if (a+b) % (1 << ((t+1)//2)) == 0:
                for e in (0, 1):
                    u[node(i, j, e)] = 0
    for i, j in product(oldu, oldv):
        if (i[0] ^ j[0]) % 2 == 0:
            p[node(i, j)] = oldv[j]*pow(3, -1, q) % q
    assert set(p.values()) == set(range(q))
    assert set(s.values()) == set(range(0, r, 2))
    assert set(v.values()) == set(range(r))
    return p, s, u, v


def check_depth(last):
    empty = {bytes([0]): 0}
    groups = (empty,)*4
    log_orders = (0, 0, 0, 0)
    comparisons = 0
    for t in range(last):
        p, s, u, v = log_orders
        log_orders = (u+v-int(t > 0), 2*p-t//2,
                      1+2*s-max(0, (t+1)//2-1), 1+2*p-t//2)
        previous = groups
        groups = images(previous, t)
        x = conjugator(t)
        for k, group in enumerate(groups):
            assert len(group) == (1 << log_orders[k])
            is_group(group)
            assert {bytes(z % (1 << t) for z in g[:1 << t])
                    for g in group} == set(previous[k])
            pairs = [sections(g) for g in group if g[0] % 2 == 0]
            left, right = ({a[i] for a in pairs} for i in (0, 1))
            assert left == set(previous[(2, 0, 1, 0)[k]])
            if k == 3:
                right = {after(x, j, x) for j in right}
            assert right == set(previous[(3, 0, 1, 0)[k]])
            comparisons += len(group)
        if t < 6:
            # Completely independent positive-word BFS in the ambient group.
            ambient = build(t+1, 1, 2)
            m = 1 << ((t+1)//2)
            for k, group in enumerate(groups):
                for g, value in group.items():
                    a, b = ambient[g]
                    expected = ((value, 3*value), (0, value), (0, 0),
                                (value, 3*(g[0] % 2)))[k]
                    assert (a-expected[0]) % m == (b-expected[1]) % m == 0
    if last == 8:
        assert log_orders == (12, 11, 8, 12)
    print(comparisons, "actions checked through depth", last, "final orders",
          [len(G) for G in groups])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O")
    local_checks()
    check_depth(8 if args.extended else 7)
