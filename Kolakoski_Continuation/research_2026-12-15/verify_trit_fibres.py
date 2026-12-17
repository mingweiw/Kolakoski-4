#!/usr/bin/env python3
"""Position-tree cut, flow and conditional history checks. No large jobs."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from verify_returns import expand


def child(z):
    if z:
        yield z[1:]
        if z[0] == 2:
            if len(z) == 1:
                yield ()
            else:
                w, exit_colors = expand((z[1],), z[2:])
                yield (z[1],)+exit_colors


def levels(z):
    """Literal labels of all path prefixes in one history."""
    layers = [[()]]
    for a in z:
        # a is the next entering color, or the initial seed.
        row = (a,) if len(layers) == 1 else expand(row, (a,))[0]
        layer = [x+(t,) for x, digit in zip(layers[-1], row, strict=True)
                 for t in ((0,) if digit == 1 else (1, 2))]
        layers.append(layer)
    return layers


def exhaustive(layer, base):
    """Test all subsets of internal nodes as the sites where the path stops."""
    n, = {len(p) for p in layer}
    inner = sorted({p[:i] for p in layer for i in range(n)})
    best = None
    cuts = 0
    for f in product((0,1), repeat=len(inner)):
        chosen = {x for x,a in zip(inner,f,strict=True) if a}
        if any(u[:j] in chosen for u in chosen for j in range(len(u))):
            continue
        chosen.update(p for p in layer if all(p[:j] not in chosen for j in range(n)))
        cost = sum(base**(-len(u)) for u in chosen)
        best = cost if best is None else min(cost, best)
        cuts += 1
    return best,cuts


def checks(depth, explicit, tail):
    q = F(3,2)
    cuts = trees = compat = identities = seeds = 0
    for base in (F(7,5), q, F(8,5)):
        @lru_cache(None)
        def cap(z):
            if not z:
                return F(1)
            return min(F(1),sum(map(cap,child(z)))/base)

        def flow(z, total):
            if not z:
                return [total]
            data = list(child(z))
            s = sum(map(cap,data))
            return [f for v in data for f in flow(v, total*cap(v)/s)]

        for n in range(depth+1):
            seen = set()
            for z in product((1,2),repeat=n):
                layers = levels(z)
                leaf = layers[-1]
                seen.update(leaf)
                trees += 1
                cost = cap(z)
                assert cost <= min(len(a)*base**(-j) for j,a in enumerate(layers))
                if n:
                    assert cost <= cap(z[:-1]) <= cost*base
                if n <= explicit:
                    brute, count = exhaustive(leaf,base)
                    cuts += count
                    assert brute == cost
                mass = flow(z,cost)
                assert len(mass)==len(leaf) and sum(mass)==cost
                for j in range(n+1):
                    prefix = Counter()
                    for w,m in zip(leaf,mass,strict=True):
                        prefix[w[:j]] += m
                    assert set(prefix)==set(layers[j]) and max(prefix.values())<=base**(-j)
                    compat += len(prefix)
                if n >= 3 and z[0] == 2:
                    row = expand((2,),z[1:]+(1,))[0]
                    assert len(row)==len(leaf) and 5*min(Counter(row).values())>=len(row)
                    assert len(set(row))==2
                    seeds += 1
                if n > depth-tail:
                    continue
                observed = [Counter() for _ in leaf]
                for v in product((1,2),repeat=tail):
                    following = [z+v]
                    for _ in range(n):
                        following = [u for t in following for u in child(t)]
                    assert len(following)==len(leaf)
                    bound = F(0)
                    # Also compute each residual history directly from the prefix sums.
                    pos = list(range(len(leaf)))
                    row = expand((z[0],),z[1:]+(v[0],))[0] if z else (v[0],)
                    raw = [(row[i],) for i in pos]
                    for color in v[1:]:
                        raw = [code+(color if i%2==0 else 3-color,)
                               for code,i in zip(raw,pos,strict=True)]
                        pos = [sum(row[:i]) for i in pos]
                        row = expand(row,(color,))[0]
                    assert following == raw
                    for counter, state, mass_i in zip(observed,following,mass,strict=True):
                        counter[state] += 1
                        bound += mass_i * cap(state)
                    assert cap(z+v)>=bound
                    identities += len(following)
                assert all(len(cnt)==1<<tail and max(cnt.values())==1 for cnt in observed)
            assert len(seen)==3**n
    print(f"Verified {trees} cut minima including {cuts} explicit cuts, "
          f"{compat} flow caps, {identities} future histories, {seeds} seed-2 estimates")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    checks(9 if args.extended else 7, 4, 3)
