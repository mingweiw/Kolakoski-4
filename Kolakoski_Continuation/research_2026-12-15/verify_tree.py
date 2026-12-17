#!/usr/bin/env python3
"""Test the single-tree identities in both signs, including boundary terms."""
import argparse
from functools import lru_cache
from itertools import groupby
from itertools import product

from verify_factors import driver, pattern


@lru_cache(maxsize=None)
def advance(x, h, z):
    if not h:
        return 0
    b = z & 1
    w = advance(1+b, h-1, z >> 1)
    if x == 2:
        w = advance(2-b, h-1, w)
    return 2*w+1-b


def translate(z, steps):
    """Maintain actual digits between a cut and its shifted copy."""
    gap, left, ans = "", False, 0
    for j, e in enumerate(steps):
        b = (z >> j) & 1
        r = b ^ (len(gap) & 1)
        ans |= r << j
        color = 2-(r if left else b)
        u = []
        for a in gap:
            u.append(str(color)*int(a))
            color = 3-color
        gap = "".join(u)
        if e == 1:
            if gap and left:
                gap = gap[1:]
            else:
                gap += str(2-r)
                left = False
        if e == -1:
            if gap and not left:
                gap = gap[:-1]
            else:
                gap = str(1+r)+gap
                left = True
    return ans


@lru_cache(maxsize=65536)
def switched(x, z, steps):
    if not steps:
        return 0
    b, y = z & 1, z >> 1
    c = 2-b
    if steps[0] == 0:
        strip = [c]*x
    elif x == 1:
        strip = [3-c]
    else:
        strip = [3-c, c] if steps[0] == -1 else [c, 3-c]
    for a in strip:
        y = switched(a, y, steps[1:])
    return 2*y+1-b


def conjugacies(h, mixed=True):
    r = range(2**h)
    tot = 0
    zero = (0,)*h
    for steps in (product((-1, 0, 1), repeat=h) if mixed else [(-1,)*h, (1,)*h]):
        table = [translate(z, steps) for z in r]
        assert sorted(table) == list(r)
        for x in (1, 2):
            for z, t in enumerate(table):
                a = switched(x, t, steps)
                assert a == table[switched(x, z, zero)]
                if steps == (-1,)*h:
                    assert a == advance(x, h, t)
                tot += 1
    return tot


def step(x, h, z):
    w = advance(x, h+1, z)
    assert advance(x, h+1, z+2**h) == w ^ (2**h)
    assert advance(x, h, z) == w % 2**h
    return w % 2**h, 1-2*(w >> h)


def occurrences(raw, v, X):
    j = raw.find(v)
    while 0 <= j < X:
        yield j
        j = raw.find(v, j+1)


def changes(events, starts, ordinary, signed):
    for x in starts:
        events.append((x, ordinary, signed*(-1)**x))


def verify(events):
    # Simultaneous updates at j are a single event at cutoff j+1.
    x = y = hits = a = b = 0
    for j, group in groupby(sorted(events), lambda row: row[0]):
        for _, c, s in group:
            x += c
            y += s
        hits += 1
        a = max(a, abs(x))
        b = max(b, abs(y))
    assert a <= 1 and b <= 2, (a, b)
    return hits, a, b


def joint(rows, h):
    """Across both equations the two endpoint losses are exclusive."""
    delta = {}
    for row in rows:
        x = y = 0
        for j, group in groupby(sorted(row), lambda q: q[0]):
            dx, dy = -abs(x), -abs(y)
            for _, a, b in group:
                x += a
                y += b
            r = delta.setdefault(j, [0, 0])
            r[0] += dx+abs(x)
            r[1] += dy+abs(y)
    total = signed = 0
    for j in sorted(delta):
        a, b = delta[j]
        total += a
        signed += b
        assert 0 <= total <= 1+(h == 1) and 0 <= signed <= 1+(h == 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extended", action="store_true")
    extended = ap.parse_args().extended
    H, X = (10, 16384) if extended else (7, 1024)
    w = driver(X+2**(H+3))
    S = [0]
    for c in w:
        S.append(S[-1]+int(c))
    before = {0: list(occurrences(w, "2", X))}
    prefix = before[0]
    checks = events = sites = 0
    peak = [0, 0, 0, 0]
    for h in range(1, H+1):
        m = 2**(h-1)
        count = {}
        for t in range(3):
            for c in range(2*m):
                x = pattern("W", h, c, t, 0)
                count[t, c] = list(occurrences(w, x, X))
                checks += 1
        for c in range(2*m):
            assert sorted(count[1, c]+count[2, c]) == count[0, c]
        # Construct the independent list by expanding roots backward
        # from the one-sided driver. Check all nonempty cylinders.
        code = {z: [] for z in range(2*m)}
        for i in range(1, X):
            c = 0
            j = i
            for a in range(h):
                c |= (j & 1) << a
                j = S[j]-1
                if j >= X:
                    break
            if j >= X:
                break
            code[c].append(j)
            assert j in count[int(w[i]), c]
            assert advance(int(w[i]), h, c) == next_code(i+1, h, S)
            sites += 1
        for c in range(2*m):
            assert code[c] == count[0, c]
        prefix = [S[i] for i in prefix if i % 2 == 0 and S[i] < X]
        A = pattern("W", h, 0, 3, 0)
        assert prefix == list(occurrences(w, A, X))
        assert prefix == list(occurrences("1"+w, "1"+A, X))

        e, f = [[] for _ in range(m)], [[] for _ in range(m)]
        for z in range(m):
            y, a = step(1, h-1, z)
            changes(e[z], before[z], 1, 1)
            changes(e[z], count[0, 2*z+1], -1, -1)
            changes(e[y], count[2, 2*z], -1, -a)
            y, a = step(2, h-1, z)
            u, b = step(1, h-1, y)
            changes(f[z], count[0, 2*z], 1, 1)
            changes(f[y], count[1, 2*z+1], -1, -a)
            changes(f[u], count[2, 2*z+1], -1, -a*b)
        for offset, rows in enumerate((e, f)):
            for row in rows:
                hits, a, b = verify(row)
                events += hits
                for j, v in enumerate((a, b)):
                    i = 2*offset+j
                    peak[i] = max(peak[i], v)
        joint(e+f, h)
        before = {c: count[2, c] for c in range(2*m)}
    print(f"{checks} bispecial words, {sites} root lifts, {events} event positions")
    print(f"Through height {H}, cutoffs 1..{X}, max absolute residuals", *peak)
    n = conjugacies(6 if extended else 4)+conjugacies(12 if extended else 8, False)
    print(n, "exact changes of entering coordinates")


def next_code(i, h, S):
    z = 0
    for a in range(h):
        z |= (i & 1) << a
        if a+1 < h:
            # The next root need not fit the tested cutoff.
            assert i < len(S)
            i = S[i]-1
    return z


if __name__ == "__main__":
    main()
