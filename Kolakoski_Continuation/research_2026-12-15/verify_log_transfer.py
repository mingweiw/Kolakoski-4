#!/usr/bin/env python3
"""Finite counting tests for log_transfer.md on both fixed words."""
import argparse
from itertools import accumulate

from verify_observations import word_and_integral


def stopped(s, count, height, a, d, c, b):
    # Residual is F/d and slope is a/d.  At the start of step i,
    # unscaled U_i has denominator d*a**(i-1) for i > 0.
    cuts = list(range(count))
    active = [True]*count
    totals = [0]*count
    stops = cover = large = 0
    ai = di = 1
    for i in range(height+1):
        points = []
        offsets = [z*di-ai*n for n, z in enumerate(cuts) if active[n]]
        if offsets:
            assert max(offsets)-min(offsets) <= 2*b*ai
        for n, z in enumerate(cuts):
            if not active[n]:
                continue
            F = abs(d*s[z]-a*z-c)
            if F*F*di > b*ai*d*d:
                radius = min(F*di, b*ai*d)//(2*d*di)
                points.append((z-radius, 1))
                points.append((z+radius+1, -1))
                large += 1
                for k in range(max(0, z-radius), z+radius+1):
                    assert 4*(d*s[k]-a*k-c)**2*di > b*ai*d*d
                    cover += 1
            totals[n] = totals[n]*a + F*di
            if totals[n] > b*d*ai:
                active[n] = False
                stops += 1
        total = 0
        for _, inc in sorted(points):
            total += inc
            assert 0 <= total <= 3*b+1
        assert total == 0
        ai *= a
        di *= d
        cuts = [s[z] for z in cuts]
    return stops, large, cover


def matched(w, s, count, height):
    L = 8
    table = {}
    matches = clipped = free = steps = 0
    for start in range(count):
        cuts = [start]
        for _ in range(height):
            cuts.append(s[cuts[-1]])
        digits = bytes(w[start:start+L])
        key = digits, tuple(z % 2 for z in cuts[:-1])
        older = table.setdefault(key, cuts)
        if older is cuts:
            continue
        matches += 1
        left, right = older[0]+L, start+L
        for i, (m, n) in enumerate(zip(older[:-1], cuts[:-1])):
            steps += 1
            assert right-n == left-m and w[m:left] == w[n:right]
            a, d = 77, 51
            error = d*(s[n]-s[m])-a*(n-m)
            threshold = 2*d
            width = min((left-m)//2, a**i//d**i)
            assert width
            good = diff = 0
            for j in range(2*width-1):
                x = d*s[m+j]-a*(m+j)
                y = d*s[n+j]-a*(n+j)
                assert y-x == error
                x1 = min(threshold, max(x, -threshold))
                y1 = min(threshold, max(y, -threshold))
                assert 0 <= error*(y1-x1) <= error*error
                if (x1, y1) == (x, y):
                    good += 1
                else:
                    clipped += 1
                diff += y1-x1
            if 2*good >= 2*width-1:
                free += 1
                assert 2*abs(diff) >= (2*width-1)*abs(error)
            left, right = s[left], s[right]
    return matches, steps, clipped, free


def codes(s, count, height):
    tests = 0
    for h in range(1, height+1):
        for g in range(0, count, 2**h):
            seen = set()
            for n in range(g, min(count, g+2**h)):
                z = n
                path = []
                for _ in range(h):
                    t = 2*s[z]-3*z
                    assert (t-z) % 2 == 0
                    path.append(t)
                    z = s[z]
                assert tuple(path) not in seen
                seen.add(tuple(path))
                tests += 1
    return tests


def main(extended):
    count, height = (4096, 11) if extended else (512, 7)
    w = word_and_integral(500*count)[0]
    sums = [0]*8
    for word in (w, b"\x01"+w):
        s = list(accumulate(word, initial=0))
        for a, d, c, b in [(3, 2, 0, 4), (3, 2, 11, 16),
                           (77, 51, -120, 9), (34, 23, 113, 36),
                           (1199, 800, -700, 12), (1201, 800, 2400, 8)]:
            for i, v in enumerate(stopped(s, count, height, a, d, c, b)):
                sums[i] += v
        for i, v in enumerate(matched(word, s, count, height//2+1), 3):
            sums[i] += v
        sums[7] += codes(s, count, height)
    assert min(sums) > 0
    print("First crossings, large cuts, neighborhood sites", *sums[:3])
    print("Matched pairs, levels, clipped offsets, half-free levels", *sums[3:7])
    print("Central integer records", sums[7])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--extended", action="store_true")
    main(parser.parse_args().extended)
