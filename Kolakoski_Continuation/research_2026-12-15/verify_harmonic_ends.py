#!/usr/bin/env python3
"""Exact harmonic tests for one and two end digits and the mean sign."""
from argparse import ArgumentParser
from itertools import accumulate
from math import lcm
from pathlib import Path

from verify_complexity import DATA, extend, rows, compare
from verify_height_windows import rectangle

HEADER = ("h,words,mass_1e18,empty_1e18,one_1e18,two_1e18,"
          "sign_1e18,pair_excess_1e18,mean_square_1e18,plain_sign_1e18")
SCALE = 10**18
FLIP = bytes.maketrans(b"\x01\x02", b"\x02\x01")
BITS = bytes.maketrans(b"\x01\x02", b"\x00\x01")


def children(w, u, b):
    return extend(w, 1, True), sum(w[:u]), sum(w[-b:])


def tree(s, h):
    """One representative of each final complementary pair."""
    w = bytes([s]) if s else b""
    first = extend(w, 1, True)
    assert len(first) == s+2
    stack = [(first, max(1, s), max(1, s), 1)]
    geom = [0, 0, 0]
    while stack:
        w, u, b, j = stack.pop()
        m = len(w)+4
        assert 1 <= u and 1 <= b and u+b <= len(w)
        if h == j:
            for i, v in enumerate((m,u,b)):
                geom[i] += v
            yield w, u, b
            continue
        lo = children(w, u, b)
        hi = children(w.translate(FLIP), u, b)
        for i, val in enumerate((m,u,b)):
            a, z = lo[i], hi[i]
            if i == 0:
                a, z = len(a)+4, len(z)+4
            assert a+z == 3*val  # martingale with final orientation hidden
        stack.extend([(*lo, j+1), (*hi, j+1)])
    assert geom == [3**(h-1)*x for x in (s+6, max(1,s), max(1,s))]


def direct(s, h):
    """Reconstruct the cuts independently, then visit every trim pair."""
    hist = {}
    for p in range(0, 2 << h, 2):
        w, _, u, start = rectangle(h,p,s)
        for i in range(u):
            for j in range(start+1, len(w)+1):
                v = w[i:j]
                q = hist.setdefault(len(v), [0]*4)
                q[0] += 1
                q[1] += v[0] == v[-1]
                q[2] += v[:2] == v[-2:]
                q[3] += (2*v.count(2)-len(v))**2
    return {n:tuple(a) for n,a in hist.items()}


def counts(s, h, maximum, width, direct_check):
    """Convolve separate starts and ends, evaluating polynomials at 256**width.

    The coefficients count words by n, equal digits, matching two-digit
    windows in reading order, and the sum of squared digit excesses.
    """
    step = 8*width

    def pack(values):
        return int.from_bytes(b"".join(z.to_bytes(width,"little") for z in values),"little")

    def signed(raw, total):
        v = bytearray(width*len(raw))
        v[::width] = raw.translate(BITS)
        return 2*int.from_bytes(v,"little")-total

    def signs(raw, alt, total):
        x = signed(raw, total)
        y = signed(alt, total)
        # The sign of equality is the product of the two digit signs.
        z = signed(bytes(1+(a == b) for a,b in zip(raw,alt,strict=True)), total)
        return x, y, z

    one = [(1 << (step*i))//((1 << step)-1) for i in range(maximum+1)]
    count = equal = two = squares = 0
    for w, u, b in tree(s, h):
        L = len(w)
        assert u+b <= L <= maximum
        # i and j both run backwards, so lengths begin at L-u-b+2.
        shift = step*(L-u-b+2)
        a, z = one[u], one[b]
        n = a*z
        x, y, t = signs(w[:u][::-1], w[1:u+1][::-1], a)
        f, g, r = signs(w[L-b-1:L-1], w[L-b:], z)
        p = list(accumulate((2*d-3 for d in w), initial=L))
        left, right = p[:u][::-1], p[L-b+1:]
        d = (pack(k*k for k in left)*z + pack(k*k for k in right)*a
             - 2*pack(left)*pack(right))
        count += n << shift
        equal += (n+x*g) << shift
        two += (n+x*f+y*g+t*r) << shift
        squares += d << shift
    # Restore the missing complementary orientations.
    assert two % 2 == 0
    result = {}
    cols = [(x.to_bytes(width*(maximum+1),"little"))
            for x in (2*count, equal, two//2, 2*squares)]
    for n in range(maximum+1):
        q = tuple(int.from_bytes(x[n*width:(n+1)*width],"little") for x in cols)
        if not any(q):
            continue
        a,m,t,z = q
        assert n >= 2 and a > 0 and m <= a and t <= a and z <= a*n*n
        result[n] = q
    if direct_check:
        assert result == direct(s, h)
    return result


def test(h, row, ends, direct_check):
    nwords = int(row["words"])
    maximum = int(row["maximum"])
    assert h == int(row["height"]) == int(ends["h"])
    # Every final coefficient is <= words * maximum**2.
    # There are no carries, including when recovering complements.
    width = ((nwords*maximum**2).bit_length()+7)//8
    scale = lcm(*range(1,maximum+1))
    sums = []
    for s in range(3):
        d = counts(s, h, maximum, width, direct_check)
        nc = total = diff = sign = pairs = sq = 0
        for n,(a,m,t,z) in d.items():
            k = scale//n
            nc += a
            total += a*k
            diff += 2*m-a
            sign += (2*m-a)*k
            pairs += t*k
            sq += z*k**3
        sums.append((nc,total,diff,sign,pairs,sq))
    plain = [sum(r) for r in zip(*sums,strict=True)]
    _,mass,_,sign,pairs,sq = [2*x+y+z for x,y,z in zip(*sums,strict=True)]
    assert plain[0] == nwords and plain[2] == int(ends["excess"])
    assert sums[0][0] == int(row["empty"]) and sums[0][2] == int(ends["empty_excess"])
    denom = 2*3**h*scale
    assert (int(row["harmonic_lower_1e24"])*denom <= 10**24*mass
            <= int(row["harmonic_upper_1e24"])*denom)
    return (h, nwords, SCALE*mass//denom, *(SCALE*t[1]//(3**h*scale) for t in sums),
            SCALE*sign//mass, SCALE*(18*pairs-5*mass)//(18*mass),
            SCALE*sq//(mass*scale**2), SCALE*plain[3]//plain[1])


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--path", type=Path, default=DATA/"harmonic_ends.csv")
    p.add_argument("--write", action="store_true")
    p.add_argument("--through", type=int)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    heights = list(rows(DATA/"height_counts.csv"))
    ends = list(rows(DATA/"endpoint_test.csv"))
    if not args.write:
        saved = list(rows(args.path))
        assert args.path.read_text().splitlines()[0] == HEADER
        last = len(saved)
    else:
        last = 13
    stop = args.through or (last if args.write or args.extended else min(last,8))
    assert 1 <= stop <= min(len(ends),len(heights)-1)
    if not args.write:
        assert stop <= last
    table = []
    for h in range(1,stop+1):
        entry = test(h, heights[h], ends[h-1], h <= (7 if args.extended else 5))
        print("height",h,"words",entry[1],"sign x 1e18",entry[6],flush=True)
        table.append(entry)
        if not args.write:
            assert entry == tuple(map(int,saved[h-1].values()))
    if args.write or stop == last:
        compare(args.path, HEADER, table, args.write)
    print("Exact harmonic tests passed through height", stop)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
