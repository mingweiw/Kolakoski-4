#!/usr/bin/env python3
"""Exact nested range identities and independent checks of rank bounds."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
from random import Random

from verify_complexity import log_bounds
from verify_observations import word_and_integral
from verify_reciprocal import rank


def vectors(x, p, q):
    # Verify the rank bound using the actual widths at every height.
    rows = [[a-b for a, b in zip(y, x[0])] for y in x[1:]]
    if not rows:
        return
    d = rank(rows)
    assert d > 0
    M = max(y[0] for y in rows)
    widths = []
    for j in range(1, len(x[0])):
        e = [q*b[j]-p*b[j-1] for b in x]
        widths.append(max(e)-min(e))
    # Lower bound both right-hand terms by directed rounding.
    lo, hi = log_bounds(F(2))
    z = 1+d*M
    k = z.bit_length()-1
    u = k*lo
    if z > 1 << k:
        u += log_bounds(F(z, 1 << k))[0]
    lower = F(isqrt(d*10**16), 10**8)
    if sum(widths):
        assert d*hi <= u+2*lower*F(sum(widths), q)
    else:
        assert 2**d <= z


def branches(w, s, m, levels, p, q):
    def lift(i, depth):
        v = [i]
        for _ in range(depth):
            v.append(s[v[-1]])
        return v

    H = levels[-1]
    prefix = lift(m, H)
    assert prefix[-1] < len(s)
    terms = [q*s[i]-p*i for i in range(prefix[-1]+1)]
    C = max(terms)-min(terms)
    total = [0]*(H+1)
    checks = paths = 0
    parents = [0]
    count = []
    stages = []
    before = 0
    for end in levels:
        t = end-before
        upper = lift(parents[0]+m, t)[-1]
        lower = lift(parents[0], t)[-1]
        assert 3**t*(upper-lower-2) >= 4**t*(m-2)
        groups = defaultdict(list)
        for i in range(lower, upper-m+1):
            name = bytes(w[i:i+m]), tuple(j & 1 for j in lift(i, H-end)[:-1])
            groups[name].append(i-lower)
        # All later integrations of the selected occurrences must coincide.
        offsets = max(groups.values(), key=len)
        assert len(offsets)*len(groups) >= upper-lower+1-m
        children = []
        count.append(len(offsets))
        by_height = {}
        for u in parents:
            a = lift(u, t)[-1]
            b = lift(u+m, t)[-1]
            assert w[a:b] == w[lower:upper]
            roots = [a+i for i in offsets]
            X = [lift(i, H-end) for i in roots]
            Y = [lift(i+m, H-end) for i in roots]
            vectors(X, p, q)
            origin = lift(a, H-end)
            for j, start in enumerate(origin):
                for x, y in zip(X, Y):
                    assert w[x[j]:y[j]] == w[X[0][j]:Y[0][j]]
                    checks += 1
                options = [terms[x[j]]-terms[start] for x in X]
                assert by_height.setdefault(j, options) == options
            children.extend(roots)
        for j, z in by_height.items():
            total[end+j] += max(z)-min(z)
        stages.append((end, children, list(by_height.values())))
        parents = children
        before = end
    for v in range(H+1):
        old = [0]
        expected = [0]
        depth = 0
        for end, children, options in stages:
            if end > v:
                break
            old = children
            depth = end
            expected = [a+b for a in expected for b in options[v-end]]
        actual = [terms[lift(x, v-depth)[-1]] for x in old]
        assert actual == expected
        paths += len(actual)
        assert max(actual)-min(actual) == total[v] <= C
    assert sum(total[:H]) <= H*C
    return count, paths, checks


def main(extended):
    cases = [(1, [15, 20, 22]), (1, [16, 21, 23]), (4, [17, 23, 24])]
    if extended:
        cases.extend([(1, [20, 27, 30]), (2, [20, 26, 29]), (4, [21, 27, 29])])
    w, s = word_and_integral(3500000 if extended else 270000)
    paths = checks = multiple = 0
    for i, (m, levels) in enumerate(cases):
        p, q = [(3, 2), (147, 100), (151, 100)][i % 3]
        count, n, k = branches(w, s, m, levels, p, q)
        print(m, levels, "independent choices", count)
        multiple += sum(v > 1 for v in count) >= 2
        paths += n
        checks += k
    assert multiple >= 2
    g = Random(87761)
    for _ in range(80 if extended else 10):
        x = [[i, *g.choices(range(180), k=7)] for i in range(12)]
        vectors(x, 3, 2)
    print(paths, "paths and", checks, "equal-word comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    main(parser.parse_args().extended)
