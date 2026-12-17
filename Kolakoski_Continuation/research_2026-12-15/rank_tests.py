#!/usr/bin/env python3
"""Exact checks for cycle_rank.md, junctions.md, twelve.md and reversal_rank.md."""
import argparse
from fractions import Fraction as F
from itertools import product
from perron import disk

A = F(3, 2)
Q = 28000
U = A + F(1, 2*Q)


def central_words():
    """Recurrent part under expansion followed by deletion of both end sites."""
    graph = {}
    for n in range(1, 9):
        for w in map(''.join, product("12", repeat=n)):
            if "111" in w or "222" in w:
                continue
            graph[w] = {}
            for colors in ("12", "21"):
                raw = ''.join(colors[i % 2]*int(a) for i, a in enumerate(w))
                graph[w][colors[0]] = raw[1:-1]

    def reaches(start, end):
        seen = {start}
        todo = [start]
        while todo:
            v = todo.pop()
            if v == end:
                return True
            for u in graph.get(v, {}).values():
                if u not in seen:
                    todo.append(u)
                    seen.add(u)
        return False

    actual = {(w, i, v) for w in graph for i, v in graph[w].items()
              if reaches(v, w)}
    expected = set()
    for cycle in ("122 221", "212", "1122 1221", "2211 1221",
                  "11221 12211", "11212 21121 21211 12112"):
        u = cycle.split()
        for j, w in enumerate(u):
            i = "1" if w in {"122", "221", "2211", "11212", "21211"} else "2"
            if w == "1221":
                i = "1" if u[0] == "2211" else "2"
            expected.add((w, i, u[(j+1) % len(u)]))
    assert actual == expected, (actual-expected, expected-actual)
    print(f"Central words, {len(set(w for w, _, _ in actual))} words, "
          f"{len(actual)} recurrent transitions")


def budget(d, s, z):
    """Initial bound for |den^d P(A^s)| before any cycle factors."""
    a, u = A**s, U**s
    assert z*u*u < a and z*u < 1
    return a.denominator**d*(u-a)*((a+u)/(1+z*u))**(d-1)/(1-z*u)


def small_tests():
    z = F(4, 7)
    # Each omitted root leaves the reciprocal of |1-z*root|.
    one = budget(8, 1, z)*(1-z)
    two = budget(9, 1, z)*(1-z)**2 / ((1-z)*(1+z*z))
    assert one < 1 and two < 1
    print(f"After removing junction factors, bounds {float(one):.6f}, {float(two):.6f}")


def candidates(d, s, loops, reverse=False, *, odd_degree=None, pairs=None):
    """Monic polynomials. m[j] counts primitive cycles, including one extra loop."""
    a, u = A**s, U**s
    z = F(4, 7) if s == 1 else F(1, 3)
    num, den = a.numerator, a.denominator
    w = [den**j*num**(d-j) for j in range(d+1)]
    lim = [int(d*u**j) for j in range(d+1)]
    initial = budget(d, s, z)
    top = int(initial*(1-z)**loops)
    delta = u/a-1
    assert (1+delta)**d < 2
    h, b = delta.numerator, delta.denominator

    def explore(p, t, m, height, k, value, deriv, err):
        j = len(p)
        # t[j] = forced + j*m[j]. The current coefficient is c - m[j].
        forced = sum(i*m[i] for i in range(1, j) if j%i == 0)
        r = -forced - sum(p[j-i]*t[i] for i in range(1, j))
        assert r%j == 0
        c = r//j
        hi = (lim[j]-forced)//j
        if j == d:
            assert (k-value)%w[j] == 0
            v = (k-value)//w[j]
            count = c-v
            if not 0 <= count <= hi or (reverse and j%2 and count%2):
                return
            if odd_degree is not None and j > odd_degree and v%2:
                return
            # |k| <= delta |deriv| + delta^2 err. Also a positive
            # derivative occurs somewhere between the root and u.
            if abs(k)*b*b > h*b*abs(deriv)+h*h*err or b*deriv+2*h*err <= 0:
                return
            poly = p+[v]
            assert sum(x*y for x, y in zip(poly, w)) == k
            if disk(poly, u) and not disk(poly, a*(1-delta)):
                yield poly
            return
        if j == 1:
            hi = min(hi, loops)
        if j == 2 and pairs is not None:
            hi = min(hi, pairs)
        for count in range(hi+1):
            if count:
                height *= 1-z**j
                if height < abs(k):
                    break
            if j == 1 and count != loops:
                continue
            if j == 2 and pairs is not None and count != pairs:
                continue
            if reverse and j%2 and count%2:
                continue
            v = c-count
            if odd_degree is not None and j > odd_degree and v%2:
                continue
            x = w[j]*v
            if (value+x-k)%den**(j+1):
                continue
            exponent = d-j
            new_deriv = deriv+x*exponent
            new_err = err+abs(x)*exponent*(exponent-1)
            if j == d-1:
                if b*new_deriv+2*h*new_err <= 0:
                    break
                if abs(k)*b*b > h*b*abs(new_deriv)+h*h*new_err:
                    continue
            yield from explore(p+[v], t+[forced+j*count], m+[count], height,
                               k, value+x, new_deriv, new_err)

    for k in range(-top, top+1):
        if k%2:
            yield from explore([1], [0], [0], initial, k, w[0], d*w[0], d*(d-1)*w[0])


def main(arithmetic):
    if not arithmetic:
        from verify_complexity import DATA, rows
        row, = (x for x in rows(DATA/"fixed_summary.csv")
                if x["mode"] == "final_fixed" and int(x["h"]) == 35)
        assert int(row["q"]) == Q and int(row["roots"]) == 2**34
    central_words()
    small_tests()
    for d, s, t, rev in ((10, 1, 1, False), (11, 1, 2, True), (5, 2, 1, False)):
        remaining = list(candidates(d, s, t, rev))
        assert not remaining, remaining[:5]
        print(f"Excluded rank <= {d}, power {s}, loops {t}, reversal {rev}")
    # Restricted to the symmetric summand. The reciprocal polynomial has
    # degree <= odd_degree modulo two (None leaves this unrestricted).
    assert budget(10, 1, F(4, 7))*(1-F(4, 7))**3 < 1
    for d, t, odd, pairs in ((9, 0, None, None), (10, 2, None, None),
                             (10, 0, 0, 0), (11, 1, 1, 0),
                             (11, 2, 2, None), (11, 3, 3, None), (12, 2, 0, None)):
        remaining = list(candidates(d, 1, t, odd_degree=odd, pairs=pairs))
        assert not remaining, remaining[:5]
        print(f"Excluded symmetric rank <= {d}, loops {t}, "
              f"mod-two degree <= {odd}, pairs {pairs}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arithmetic", action="store_true")
    main(parser.parse_args().arithmetic)
