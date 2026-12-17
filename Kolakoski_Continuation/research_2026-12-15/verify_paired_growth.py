#!/usr/bin/env python3
"""Check the constants, paired projections, and common ancestors in paired_growth.md."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from verify_complexity import extend, log_bounds
from verify_observations import word_and_integral


def arithmetic():
    p = F(342, 100)
    assert 2*log_bounds(F(2))[1] < p*log_bounds(F(3, 2))[0]
    assert (F(9, 8)**4 < 2)
    x = F(1, 300)
    assert p*(p+1)/2+35*x*x/(1-2*x) < 9*F(84, 100)
    # The one-child cost bound with an exact endpoint term from a partial triple.
    for n in range(1, 401):
        assert F(n//3 + n%3, 3*n) <= F(1, 9)+F(4, 9*n)


def avoid(through):
    tests = 0
    for l in range(1, through+1):
        for w in product("12", repeat=l):
            pattern = "".join(w)
            # The state is the longest proper prefix matched at the right end.
            graph = [[] for _ in range(l)]
            for i in range(l):
                for letter in "12":
                    x = pattern[:i]+letter
                    graph[i].append(max(j for j in range(l+1) if x.endswith(pattern[:j])))
            paths = [1]+[0]*(l-1)
            a, b = [1], [0]
            for _ in range(3*l+10):
                nxt = [0]*(l+1)
                for p, edges in zip(paths, graph):
                    for j in edges:
                        nxt[j] += p
                paths = nxt[:-1]
                a.append(sum(paths))
                b.append(nxt[-1])
                assert b[-1] == 2*a[-2]-a[-1]
            for n in range(len(a)-l):
                assert a[n] <= sum(b[n+1:n+l+1])
                tests += 1
    return tests


def scans(max_h, n):
    w, s = word_and_integral(2*n+10)
    old = {}
    pairs = projections = comparisons = single = 0
    # position of the start of each h-tile after the h integrations
    endpoints = list(range(n+1))
    keys = [(a,) for a in w[:n]]
    for h in range(1, max_h+1):
        nxt = []
        for p in endpoints:
            if s[p] > n:
                break
            nxt.append(s[p])
        keys = [key+(2-u%2,) for key, u in zip(keys[:len(nxt)-1], endpoints)]
        endpoints = nxt
        reps = {key: i for i, key in enumerate(keys)}
        children = defaultdict(list)
        for key in reps:
            children[key[:-1]].append(key)
        paired = {}
        for parent, group in children.items():
            raw = bytes([parent[0]])
            for a in parent[1:]:
                raw = extend(raw, a)
            length = sum(raw)
            step, words = [], []
            for key in group:
                p = reps[key]
                i, j = endpoints[p:p+2]
                u = extend(raw, key[-1])
                assert j-i == length and w[i:j] == u
                delta = 2*sum(u)-3*length
                ratio = F(2*(s[j]-s[i]), 3*length)
                assert ratio == 1+F(delta, 3*length)
                step.append(ratio)
                words.append(u)
            if len(group) == 1:
                assert step[0] >= F(8, 9)-F(4, 9*length)
                single += 1
                continue
            assert len(group) == 2 and sum(step) == 2
            assert all(x+y == 3 for x, y in zip(*words))
            assert sum(r**(-4) for r in step)/2 >= 1
            pairs += 1
            for key in group:
                p = reps[key]
                paired[key] = p
                if h > 1:
                    for child in range(s[p], s[p+1]):
                        assert old_keys[child] in old
                        projections += 1
            # The two ancestor lengths agree for every choice of t in (5).
            p, q = map(reps.get, group)
            a, b, c, d = p, p+1, q, q+1
            for t in range(h+1, 0, -1):
                assert b-a == d-c
                if t == 1:
                    assert (a, b, c, d) == (endpoints[p], endpoints[p+1],
                                            endpoints[q], endpoints[q+1])
                a, b, c, d = s[a], s[b], s[c], s[d]
                comparisons += 1
            assert 3*length == (b-a)+(d-c)
            assert abs((b-a)-(d-c)) == abs(delta)
        old, old_keys = paired, keys
    assert pairs and single and projections and comparisons
    return pairs, single, projections, comparisons


def main():
    parser = ArgumentParser()
    parser.add_argument("--extended", action="store_true")
    ext = parser.parse_args().extended
    arithmetic()
    tests = avoid(10 if ext else 7)
    pairs, single, projections, comparisons = scans(17, 150000) if ext else scans(11, 9000)
    print(f"Paired growth checks passed for {pairs} pairs, {single} single branches, "
          f"{projections} projected edges, {comparisons} common lengths, {tests} avoidance tests")


if __name__ == "__main__":
    main()
