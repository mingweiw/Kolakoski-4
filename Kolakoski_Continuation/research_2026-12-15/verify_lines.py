#!/usr/bin/env python3
"""Verify dyadic moment statistics and bound harmonic mean-square line fits."""
import argparse
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT/"data"
RAW = "first,last,before,after,sum,squares,position,position_squares"
FIT = ("log2_N,word,W_excess,rms_fixed_lo,rms_fixed_hi,rms_fit_lo,rms_fit_hi,"
       "rms_shell_lo,rms_shell_hi,slope_lo,slope_hi")
UNIT = 1 << 160
DEC = 10**8
SLOPE = 10**15
BINS = 10


def read(file, header):
    with file.open() as f:
        assert next(f).strip() == header
        for row in csv.reader(f):
            yield tuple(map(int, row))


def shifted(row):
    # D_K(n) = D_W(n-1)-1. Positions restart at 1 inside each piece.
    a, b, v, w, s, q, j, k = row
    length = b-a+1
    u = length*(length+1)//2
    prev = s+v-w
    old = j+s+v-(length+1)*w
    return (prev-length, q+v*v-w*w-2*prev+length, old-u,
            k+q+v*v-(length+1)*w*w-2*old+u)


def literal(stop):
    # Generate both fixed words by following their runs independently.
    paths = []
    for first in (2, 1):
        w = bytearray([2, 2] if first == 2 else [1, 2, 2])
        i = 1 if first == 2 else 2
        while len(w) < stop:
            w.extend([1+((first-1+i) & 1)]*w[i])
            i += 1
        paths.append(w)
    assert paths[0][:stop-1] == paths[1][1:stop]
    return paths


def walk(w, a, b, d):
    s = q = j = k = 0
    for i in range(a, b+1):
        d += 2*w[i-1]-3
        s += d
        q += d*d
        j += (i-a+1)*d
        k += (i-a+1)*d*d
    return d, (s, q, j, k)


# (A,B,C,D,E,F) represents A x^2+2B xy+C y^2 -2D x-2E y+F.
ZERO = (0,)*6


def forms(a, b, values):
    s, q, j, k = values
    n = b-a+1
    t = n*(n+1)//2
    # For all n in [a,b], 4/(a+b)^2 <= 1/[n(a+b-n)] <= 1/(ab).
    for weight in (4*UNIT//(a+b)**2, (UNIT+a*b-1)//(a*b)):
        yield ((a+b)*n//2*UNIT, n*UNIT, ((b+1)*n-t)*weight, s*UNIT,
               ((b+1)*s-j)*weight, ((b+1)*q-k)*weight)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def eliminate(m):
    a, b, c, d, e, f = m
    assert c > 0
    return a-F(b*b, c), d-F(b*e, c), f-F(e*e, c)


def solve(poly):
    a, d, f = poly
    assert a > 0
    return f-d*d/a, d/a


def root_bounds(x, scale):
    assert x >= 0
    k = isqrt(x.numerator*scale**2//x.denominator)
    return k, k+(k*k*x.denominator < x.numerator*scale**2)


def record(total, separate):
    lower, upper = map(eliminate, total)
    fixed = lower[2], upper[2]
    lo, slope = solve(lower)
    hi, _ = solve(upper)
    shell = [solve(p)[0] for p in separate]
    assert lo <= hi and shell[0] <= shell[1] and shell[1] >= 0
    assert all(shell[i] <= (lo, hi)[i] <= fixed[i] for i in range(2))
    mass = [m[2] for m in total]
    row = []
    for l, u in (fixed, (lo, hi), shell):
        v, w = max(l, F(0))/(4*mass[1]), u/(4*mass[0])
        row += [root_bounds(v, DEC)[0], root_bounds(w, DEC)[1]]
    # The optimum slope x is within sqrt((hi-lo)/lower[0]) of slope.
    radius = root_bounds((hi-lo)/lower[0], SLOPE)[1]
    return row+[floor((slope*SLOPE-radius)/2), ceil((slope*SLOPE+radius)/2)]


def rational_reference(w, bound, results, word):
    # Test containment of the exact solution, without the interval weights.
    m = [F(0)]*6
    p = [F(0)]*6
    shell = (0,)*3
    d = 0
    tests = 0
    for n in range(1, bound+1):
        d += 2*w[n-1]-3
        t = (n, 1, F(1, n), d, F(d, n), F(d*d, n))
        p = add(p, t)
        m = add(m, t)
        if n & (n-1):
            continue
        shell = add(shell, eliminate(p))
        p = ZERO
        if n < 4:
            continue
        r = results[n.bit_length()-1, word]
        if word == "W":
            assert r[2] == d
        f = eliminate(m)
        val, slope = solve(f)
        for i, e in enumerate([f[2], val, solve(shell)[0]]):
            assert r[3+2*i]**2 <= DEC**2*e/(4*m[2]) <= r[4+2*i]**2
        assert r[9] <= SLOPE*slope/2 <= r[10]
        tests += 1
    return tests


def check(file, extended=False, binary=None):
    direct = 1 << (22 if extended else 18)
    w, k = literal(direct)
    path = [w, k]
    excess = [0, 0]
    total = [[ZERO]*2 for _ in range(2)]
    local = [[ZERO]*2 for _ in range(2)]
    shell = [[(0,)*3]*2 for _ in range(2)]
    results = {}
    prev = final = bins = checks = 0
    queries = []
    for row in read(file, RAW):
        a, b, v, z, s, q, j, k2 = row
        n = b-a+1
        assert a == prev+1 and n == 1 << max(0, prev.bit_length()-1-BINS)
        assert v == final and z % 2 == b % 2 and abs(z-v) <= n and (z-v-n) % 2 == 0
        assert 0 <= q <= n*b*b and n*q >= s*s and q <= k2 <= n*q
        assert (s-(a+b)*n//2) % 2 == (q-s) % 2 == 0
        assert j*j <= n*(n+1)*(2*n+1)//6*q
        assert (j-k2) % 2 == 0
        # Cauchy on the translated excess, with a positive weight.
        for i, vals in enumerate([(s, q, j, k2), shifted(row)]):
            if b <= direct:
                excess[i], literal_values = walk(path[i], a, b, excess[i])
                assert literal_values == vals
                if i == 0:
                    assert excess[i] == z
                checks += 1
            for u, m in enumerate(forms(a, b, vals)):
                assert m[2] > 0 and m[5] >= 0 and m[4]**2 <= m[2]*m[5]
                local[i][u] = add(local[i][u], m)
                total[i][u] = add(total[i][u], m)
        prev, final = b, z
        bins += 1
        if b & (b-1):
            continue
        if binary and b > direct:
            queries.append((b, z))
        for i, name in enumerate("WK"):
            for u in range(2):
                shell[i][u] = add(shell[i][u], eliminate(local[i][u]))
                local[i][u] = ZERO
            if b >= 4:
                power = b.bit_length()-1
                # Both rows report D_W(b) as the reference endpoint.
                results[power, name] = (power, name, z, *record(total[i], shell[i]))
    assert prev > 0 and not (prev & (prev-1))
    if binary and queries:
        import subprocess
        args = [str(binary.resolve()), "batch"]
        out = subprocess.run(args, cwd=ROOT, text=True, check=True, capture_output=True,
                             input="".join(f"sum {b}\n" for b, _ in queries)).stdout
        assert list(map(int, out.split())) == [(3*b+z)//2 for b, z in queries]
    exact = sum(rational_reference(v, min(prev, 1024), results, name)
                for name, v in zip("WK", path))
    print(f"{bins} bins through {prev}, {checks} literal comparisons, {exact} exact harmonic fits,"
          f" {len(queries)} additional endpoints.")
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extended", action="store_true")
    ap.add_argument("--raw", type=Path, default=DATA/"line_sums.csv")
    ap.add_argument("--fits", type=Path, default=DATA/"line_fits.csv")
    ap.add_argument("--binary", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    r = check(args.raw, args.extended, args.binary)
    csv_text = FIT+"\n"+"".join(",".join(map(str, row))+"\n" for row in r.values())
    if args.write:
        args.fits.write_text(csv_text)
    assert args.fits.read_text() == csv_text


if __name__ == "__main__":
    main()
