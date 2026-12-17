#!/usr/bin/env python3
"""Exact tests for the law pressure, atoms, periodic closing and maximizers."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product

from verify_complexity import extend, log_bounds

Q = F(3, 2)


def thresholds():
    lo, hi = lambda x: log_bounds(x)[0], lambda x: log_bounds(x)[1]
    for q, g, tau, t in [(8192, 18549920, 8546197, 8000), (28000, 18548248, 8547158, 29000)]:
        a, b = Q-F(1, 2*q), Q+F(1, 2*q)
        u = hi(3*b)/2
        gap = lo(F(3))-u
        assert u/lo(a) < F(g, 10**7)
        assert gap/hi(b) > F(tau, 10**7)
        assert (t+1)*hi(Q/a) < gap and (t-1)*hi(b/Q) < gap
        assert Q/a/q**2 == F(3, q*(3*q-1))
    assert Q/F(4, 3)/9 == F(1, 8)


def mean(w):
    return F(sum(w), len(w))


def primitive(w):
    for i in range(1, len(w)+1):
        if len(w) % i == 0 and w == w[:i]*(len(w)//i):
            return min(w[j:i]+w[:j] for j in range(i))


def bar(w):
    return bytes(3-x for x in w)


def mixed_step(root, n, symmetric=False):
    # The model is a mixture of periodic input laws, not infinite smooth rows.
    # Integrate complete periods to test the Palm identities at a finite depth.
    avg = sum(p*mean(w) for w, p in root.items())
    child = Counter()
    for w, mass in root.items():
        v = w*(1+len(w)%2)
        a, b = [primitive(extend(v, i)) for i in (1, 2)]
        assert a == primitive(bar(b))
        assert (a == b) == (len(w)%2 == 1)
        z = mass*mean(w)/avg
        p = F(1, 2) if symmetric else F((n+len(w)) % 7, 6)
        child[a] += p*z
        child[b] += (1-p)*z
    child = {a: p for a, p in child.items() if p}
    pushes = Counter()
    deriv = {}
    for w in child:
        # Find the start of a complete run before reading the cyclic word.
        j = next(i for i, a in enumerate(w) if a != w[i-1])
        raw = w[j:]+w[:j]
        d, last = [], 0
        for x in raw:
            if x == last:
                d[-1] += 1
            else:
                d.append(1)
                last = x
        assert max(d) <= 2
        y = primitive(bytes(d))
        deriv[w] = y
        pushes[y] += child[w]
    assert sum(child.values()) == 1
    for w in root:
        assert pushes[w] == mean(w)*root[w]/avg
    for e, mass in child.items():
        y = deriv[e]
        rev = primitive(bar(e))
        c = 1+(e == rev)
        assert avg*(mass+child.get(rev, 0)) == c*mean(y)*root[y]
    return child, deriv


def mixture_tests(depth):
    roots = {primitive(w): F(i+2, 1) for i, w in enumerate(
        [bytes([2]), bytes([1, 2]), bytes([1, 1, 2]), bytes([2, 1, 2, 2]),
         bytes([2, 2, 1, 1, 2, 1, 2])])}
    total = sum(roots.values())
    mix = {a: p/total for a, p in roots.items()}
    count = doubled = endpoints = 0
    for style in range(3):
        laws, derivs = [mix], []
        for n in range(depth):
            child, deriv = mixed_step(laws[-1], n, style == 1 or style == 2 and n % 2)
            laws.append(child)
            derivs.append(deriv)
            count += len(child)
            # Inequality (6) of law_periods, multiplied along every ancestry.
            for e, m in child.items():
                f = e
                bound = m
                for i in range(n, -1, -1):
                    symmetric = all(laws[i+1].get(primitive(bar(w))) == p
                                    for w, p in laws[i+1].items())
                    if symmetric and f != primitive(bar(f)):
                        bound *= 2
                        doubled += 1
                    f = derivs[i][f]
                    bound *= sum(p*mean(w) for w, p in laws[i].items())/mean(f)
                    assert bound <= laws[i][f]
                    endpoints += 1
    assert doubled > 0
    return count, endpoints, doubled


def lift_tests(u, depth):
    # For each orientation list project every output site to its first-level
    # ancestor. Use exact integer offsets. Period doubling is needed for odd inputs.
    w0 = bytes(u)
    starts = [(w0, F(1), F(1), None, list(range(len(w0))), None)]
    nodes = 0
    for h in range(1, depth+1):
        nxt = []
        ideal = Counter()
        count = 0
        moment = Counter()
        for w, p, growth, keys, origins, cuts in starts:
            doubled = 1+len(w)%2
            parent = w*doubled
            for i in (1, 2):
                word = extend(parent, i)
                g = growth*mean(w)
                assert len(word) == sum(parent)
                new_keys, new_origins, new_cuts = [], [], []
                orient = i
                for j, a in enumerate(parent):
                    k = j % len(w)
                    if h == 1:
                        key = (orient,)
                        new_cuts.extend([True]*a)
                    else:
                        if cuts[k]:
                            key = keys[k]+(orient,)
                        new_cuts.extend([cuts[k]]+[False]*(a-1))
                    new_keys.extend([key]*a)
                    new_origins.extend([origins[k]]*a)
                    orient = 3-orient
                assert len(word) == len(new_keys)
                prob = p*mean(word)/3
                count += prob
                new = (word, prob, g, new_keys, new_origins, new_cuts)
                nxt.append(new)
                # Product of means equals mean physical width at the initial seeds.
                # Each original position occurs as many times as there are periods.
                mult = F(len(word), len(w0))/g
                assert mult.denominator == 1 and int(mult).bit_count() == 1
                widths = []
                for j in new_origins:
                    if not widths or widths[-1][0] != j:
                        widths.append([j, 1])
                    else:
                        widths[-1][1] += 1
                if len(w0) >= 2:
                    assert len(widths) == len(w0)*mult
                    assert F(sum(b for _, b in widths), len(widths)) == g
                    for t in (-2, 2):
                        assert g**t <= sum(F(b)**t for _, b in widths)/len(widths)
                for key, x in Counter(new_keys).items():
                    ideal[key] += prob*Q*x/(mean(word)*len(word))
                moment[0] += 1
                moment[1] += g
                nodes += 1
        assert count == 1 and sum(ideal.values()) == 1
        assert len(ideal) == 2**h
        for k, p in ideal.items():
            y = bytes(k[:1])
            for i in k[1:]:
                y = extend(y, i)
            assert p == F(len(y), 2*3**(h-1)), (u, k, p, len(y))
        assert moment[0] == 2**h and moment[1] == 2*mean(u)*3**(h-1)
        starts = nxt
    return nodes


def cycle_kernel():
    tests = 0
    for k in range(1, 11):
        # Abstract finite cycles of laws with prescribed means. Test both
        # changes of density, including the direction in the equivariant kernel.
        ds = [F(11+(j**2+j)%4, 8) for j in range(k)]
        labels = range(k)
        def dlaw(mix):
            w = [mix[(i-1)%k]/ds[i] for i in labels]
            return [x/sum(w) for x in w]
        base = [F(2*i+1, k*k) for i in labels]
        laws = [base]
        for _ in labels:
            laws.append(dlaw(laws[-1]))
        assert laws[-1] == base
        avgs = [sum(d*x for d, x in zip(ds, u)) for u in laws[:k]]
        for j in range(k+1):
            for i in labels:
                ratio = F(1)
                for offset in range(1, k-j+1):
                    ratio *= avgs[(j+offset)%k]/ds[(i+offset)%k]
                assert laws[j][i]*ratio == base[(i-j)%k]
                tests += 1
    return tests


def periodic_closing():
    # Synthetic k-step mass operators A^k e_j = e_{j+1}/g_j on a cycle.
    # Arrange for the geometric mean to be rational and use exact damping.
    tests = 0
    for k in range(1, 7):
        r = Q**k
        for size in range(2, 14):
            a = [F(1000 + (j*j + 2*k*j) % 41, 1000) for j in range(size)]
            g = [r*a[j]/a[(j+1)%size] for j in range(size)]
            for d in (F(2, 3), F(9, 10), F(999, 1000)):
                # Sum all translates of d**abs(j) in each residue class.
                damping = [(d**j+d**(size-j))/(1-d**size) for j in range(size)]
                mix = [x*y for x, y in zip(a, damping)]
                err = sum(abs(mix[j-1]/g[j-1]-mix[j]/r) for j in range(size))
                assert err <= sum(mix)*(1/d-1)/r
                assert all(a[j-1]/g[j-1] == a[j]/r for j in range(size))
                tests += 1
    return tests


def main():
    parser = ArgumentParser()
    parser.add_argument("--extended", action="store_true")
    ext = parser.parse_args().extended
    thresholds()
    nodes = sum(lift_tests(w, 7 if ext else 5)
                for j in range(2, 6 if ext else 5)
                for w in product((1, 2), repeat=j))
    n, steps, doubles = mixture_tests(6 if ext else 4)
    print(f"Law tests passed for {nodes} cyclic lifts, {n} mixture components, "
          f"{steps} mass comparisons ({doubles} doubled), {cycle_kernel()} density "
          f"changes, {periodic_closing()} closing tests and both numerical thresholds.")


if __name__ == "__main__":
    main()
