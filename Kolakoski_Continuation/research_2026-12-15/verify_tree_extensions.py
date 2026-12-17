#!/usr/bin/env python3
"""Small transitive actions and transport counts by actual decoder products."""
import argparse
from collections import Counter, deque
from itertools import product

from canonical_cycle import actions


def group(r):
    width = 4**r
    generators = [bytes(list(g))+bytes(256-width) for g in actions(2*r)]
    identity = bytes(range(width))
    known = {identity}
    q = deque([identity])
    while q:
        u = q.popleft()
        for g in generators:
            v = u.translate(g)
            if v not in known:
                known.add(v)
                q.append(v)
    return sorted(known)


def trees(r):
    # List the 2^r leaves in order of the r free bits.
    def address(word, label):
        out = 0
        for i in range(r):
            free = (word >> i) & 1
            node = (1 << i)-1+word % (1 << i)
            out |= free << (2*i)
            out |= (free ^ label[node]) << (2*i+1)
        return out
    return [bytes(address(w, label) for w in range(1 << r))
            for label in product(range(2), repeat=(1 << r)-1)]


def portrait(t, r):
    # Record the flip and the input vertex in each visible generation.
    out = {}
    for u, v in enumerate(t):
        for i in range(r):
            key = (i, u % (1 << i))
            flip = ((u ^ v) >> i) & 1
            assert out.setdefault(key, flip) == flip
    return out


def node(w, i):
    return (1 << i)-1+w % (1 << i)


def check(r, all_inputs):
    actions = group(r)
    labels = trees(r)
    m = len(labels)
    num = 1 << r
    assert m == 2**(num-1)
    lookup = {bytes(sorted(l)): i for i, l in enumerate(labels)}
    free = [sum(((v >> (2*i)) & 1) << i for i in range(r)) for v in range(4**r)]
    trans = [(g+bytes(256-len(g)), bytes(free[y] for y in g)+bytes(256-len(g))) for g in actions]
    table = list(product(range(2), repeat=num-1))
    cuts = range(m) if all_inputs else [0, 1, m//2, m-1]
    fixed = [[] for _ in actions]
    tested = 0
    for i in cuts:
        counts = Counter()
        free_counts = Counter()
        domain = labels[i]
        for a, (g, h) in enumerate(trans):
            b = lookup[bytes(sorted(domain.translate(g)))]
            tau = domain.translate(h)
            counts[b, tau] += 1
            free_counts[tau] += 1
            if i == b and g[0] % 2:
                fixed[a].append(i)
                assert g[0] % 4 == 3
        assert len(free_counts) == m and len(set(free_counts.values())) == 1
        assert len(counts) == m*(1 << (num//2)) and len(set(counts.values())) == 1
        # The count and the necessary condition together prove sufficiency
        # at this truncation. All lower flips are determined from the last
        # row when starting with the zero labeling as target.
        seen = Counter()
        for b, tau in counts:
            f = portrait(tau, r)
            for k in range(r-1):
                for v in range(1 << k):
                    total = f[k, v] ^ f[k+1, v] ^ f[k+1, v+(1 << k)]
                    assert total == table[i][node(v, k)] ^ table[b][node(tau[v], k)]
            if b == 0:
                # For zero target the equations determine the portrait
                # upwards from the bottom generation.
                seen[tuple(f[r-1, v] for v in range(num//2))] += 1
        assert len(seen) == 1 << (num//2) and set(seen.values()) == {1}
        tested += len(actions)
    if all_inputs:
        for g, v in zip(actions, fixed):
            if g[0] % 4 != 3:
                assert not v
                continue
            assert len(v) == 2
            assert v[0] ^ v[1] == (1 << (num//2))-1
            u = labels[v[0]][0]
            orbit = {u}
            x = g[u]
            while x != u:
                orbit.add(x)
                x = g[x]
            assert orbit == set(labels[v[0]])
        assert sum(bool(v) for v in fixed)*4 == len(actions)
    return tested


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    opt = p.parse_args()
    n = sum(check(r, r < 3 or opt.extended) for r in range(1, 4))
    print(f"{n} projected actions tested. Uniform transport and induced permutations through 3 pairs.")


if __name__ == "__main__":
    main()
