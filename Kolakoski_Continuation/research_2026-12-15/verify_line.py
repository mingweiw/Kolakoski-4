#!/usr/bin/env python3
"""Exact small Pisot exclusion and tests of the length and substitution arguments."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations

from verify_complexity import log_bounds
from verify_observations import word_and_integral
from verify_returns import expand


def plus(*terms):
    return tuple(sum(t[j] for t in terms if j < len(t))
                 for j in range(max(map(len, terms))))


def times(p, q):
    out = [0]*(len(p)+len(q)-1)
    for j, a in enumerate(p):
        for k, b in enumerate(q):
            out[j+k] += a*b
    return tuple(out)


@lru_cache(None)
def determinant(u):
    # x = X/Y. The j-th coefficient of the numerator or denominator after
    # clearing Y is a degree-one polynomial in the nonnegative parameter.
    size = len(u)
    X, Y = (800, 800), (1201, 1199)
    A = [plus(times(X, (c,)), times(Y, (-u[i-1] if i else 0,)))
         for i, c in enumerate(u)]
    B = [Y, times(X, (-1,))]+[(0, 0)]*(size-2)
    mat = []
    for i in range(size):
        row = []
        for j in range(size):
            row.append(plus(*(plus(times(B[i-k], B[j-k]),
                                   times((-1,), times(A[i-k], A[j-k])))
                              for k in range(min(i, j)+1))))
        mat.append(row)
    terms = []
    for p in permutations(range(size)):
        inv = sum(a > b for i, a in enumerate(p) for b in p[i+1:])
        term = ((-1)**inv,)
        for i, j in enumerate(p):
            term = times(term, mat[i][j])
        terms.append(term)
    out = plus(*terms)
    assert len(out) == 2*size+1
    return out


def pisot():
    # Prefix, first plausible next coefficient, last plausible (possibly smaller).
    queue = [((1,), 1, 1), ((1, 1), 1, 2), ((1, 1, 1), 2, 2),
             ((1, 1, 2), 3, 2), ((1, 1, 1, 2), 3, 3), ((1, 1, 1, 2, 3), 5, 4)]
    pending = {(1,)}
    for v, lo, hi in queue:
        pending.remove(v)
        def d(t):
            return determinant(v+(t,))
        assert max(plus(d(0), d(2), times((-2,), d(1)))) < 0
        if len(v) == 1:
            assert not any(d(0))  # impossible by equality in the Schwarz lemma
        else:
            assert max(d(lo-1)) < 0
        assert max(d(hi+1)) < 0
        if lo > hi:
            assert min(plus(d(lo-1), times((-1,), d(lo-2)))) > 0
            assert min(plus(d(hi+1), times((-1,), d(hi+2)))) > 0
        for t in range(lo, hi+1):
            assert min(d(t)) > 0
            pending.add(v+(t,))
        print("".join(map(str, v)), "allows", list(range(lo, hi+1)))
    assert not pending
    assert 2 < F(1199, 800)+F(800, 1201) < F(1201, 800)+F(800, 1199) < 3


def growth():
    lo, hi = log_bounds(F(3, 2))[0], log_bounds(F(2))[1]
    u, r = F(170952231, 10**8), F(1, 720)
    assert 1/u > F(5849587, 10**7)
    assert u*lo-hi > u*(u+1)*r*r/2+r**4*(5-3*r*r)/(1-r*r)**2


def local_tests(extended):
    n = 480 if extended else 120
    w, s = word_and_integral(3*n+50)
    for m in range(4, (240 if extended else 26)+1):
        for i in range(min(n, len(s)-m)):
            word = w[i:i+m]
            expanded = bytearray()
            for k, d in enumerate(word):
                expanded.extend([2-(i+k) % 2]*d)
            assert len(expanded) >= m+word[0]
            for k in range(word[0]+1):
                assert expanded[k:k+m] == w[s[i]+k:s[i]+k+m]
    for digits in (w[:n], bytearray([1])+w[:n-1]):
        sums = [0]
        for a in digits:
            sums.append(sums[-1]+a)
        low, high = [0], [0]
        for length in range(1, n+1):
            values = {x-y for x, y in zip(sums[length:], sums)}
            low.append(min(values))
            high.append(max(values))
            assert len(values) == max(values)-min(values)+1
        b = max(x-y for x, y in zip(high, low))
        exact = max(F(t*high[j]-j*low[t], t+j)
                    for j in range(1, n+1) for t in range(1, n+1))
        assert exact <= b <= 2*exact
        r = max((high[j]-exact)/j for j in range(1, n+1))
        deviations = [a-r*j for j, a in enumerate(sums)]
        assert max(deviations)-min(deviations) == exact


def stops(extended):
    # Count all stopped seed-2 lists. Check the states at actual positions
    # independently by integrating the triple and reading later colors.
    for m in ((2, 4, 9, 17, 32) if extended else (2, 4, 9)):
        seen = set()
        todo = [((2,), ())]
        internal = 0
        while todo:
            w, key = todo.pop()
            if len(w) >= m:
                assert len(w) < 2*m and key not in seen
                seen.add(key)
                continue
            internal += 1
            for c in (1, 2):
                out, _ = expand(w, (c,))
                todo.append((out, key+(c,)))
        h = max(map(len, seen))
        assert sum(1 << (h-len(x)) for x in seen) == 1 << h
        assert len(seen) == internal+1
        n = 100
        row, s = word_and_integral(3*(n+4)*2**h)
        labels, pairs, saved = set(), set(), {}
        prev = None
        for i in range(n):
            triple = tuple(row[i:i+3])
            e = triple.index(2)
            phase = []
            x = i
            for _ in range(h+1):
                phase.append(2-x%2)
                x = s[x]
            phase = tuple(phase)
            colors = expand(triple[:e], phase)[1] if e else phase
            key = next(colors[:k] for k in range(1, h+1) if colors[:k] in seen)
            w = expand(triple, phase[:len(key)])[0]
            assert len(w) >= m
            for k in range(len(key), h+1):
                x = i
                for _ in range(k):
                    x = s[x]
                assert tuple(w[:m]) == tuple(row[x:x+m])
                w = expand(w, (phase[k],))[0]
            rec = (triple, key)
            # Parity uniqueness is not assumed in this actual prefix. Each
            # failure of the implication must give an equal word at odd lag.
            old = saved.setdefault(rec, phase)
            if old != phase:
                k = next(j for j in range(len(phase)) if phase[j] != old[j])
                assert k >= len(key)
                assert expand(triple, old[:k])[0] == expand(triple, phase[:k])[0]
            label = (triple, phase[:h])
            if prev is not None:
                assert expand(prev[0][:1], prev[1])[1] == label[1]
                pairs.add((prev, label))
            labels.add(label)
            prev = label
        assert len(pairs) <= 2*len(labels)


def branching(extended):
    # The range identity works for every compatible length/output pair.
    # Exercise it on the Fibonacci substitution (outputs 2,1).
    def phi(word):
        return "".join("ab" if a == "a" else "a" for a in word)

    levels = ["a"]
    depth = 8 if extended else 5
    for _ in range(2*depth+1):
        levels.append(phi(levels[-1]))
    for t in (0, 1):
        word = levels[2*depth+t]
        offsets = [0]
        for j in range(depth):
            # a -> aba under phi^2. The intervening word ab equals phi(a).
            step = len(levels[2*j+t+1])
            offsets += [z+step for z in offsets]
        assert len(set(offsets)) == 2**depth
        assert all(word.startswith(levels[t], z) for z in offsets)
        for p, q in ((3, 2), (13, 8), (29, 17)):
            errors = [0]
            for a in word:
                errors.append(errors[-1]+q*len(phi(a))-p)
            vals = [errors[z] for z in offsets]
            assert max(vals)-min(vals) == sum(
                abs(q*len(levels[2*j+t+2])-p*len(levels[2*j+t+1]))
                for j in range(depth))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--extended", action="store_true")
    args = cli.parse_args()
    pisot()
    growth()
    local_tests(args.extended)
    stops(args.extended)
    branching(args.extended)
    print("Pisot exclusion on [1199/800,1201/800] and d < 1.70952231 verified")
    print("Local transition, balance comparison and branching tests passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
