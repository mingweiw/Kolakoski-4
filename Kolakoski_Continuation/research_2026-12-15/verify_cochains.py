#!/usr/bin/env python3
"""Project a tile imbalance away from gradients on the phase graph."""
import argparse
import csv
import sys
from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).resolve().parent/"data"
FILE = DATA/"phase_projection.csv"
S = 1 << 40
PREC = 10**14
HEADER = ("h", "weighted", "largest_denominator", "original_e14", "minimum_e14")


def certified(lines):
    """Return rounded rows from the integer residuals of phase_projection."""
    result = []
    for line in csv.DictReader(lines):
        h, weighted, largest, raw, value, residual, it = map(int, line.values())
        assert 1 <= h <= 22 and weighted in (0, 1) and largest >= 1
        assert (h, weighted) == (len(result)//2+1, len(result)%2)
        assert not (weighted == 0 and largest != 1)
        # The signed Laplacian is 4(I-C), bounded below by 4/d.
        d = 130*(F(7, 5)**h-1)
        unit = F(1, S*S*2**h)*F(2, 3)**(h if weighted else 2*h)
        err = 2**h if weighted else 0
        lo = max(0, value - d*largest*residual/4)
        hi = value+err
        assert 0 <= lo <= hi and lo <= raw+err
        def encode(a, b):
            l = round(a*unit*PREC)
            r = round(b*unit*PREC)
            assert l == r, (h, weighted, l, r, float((b-a)*unit))
            return l
        result.append((h, weighted, largest, encode(raw, raw+err), encode(lo, hi)))
    assert result and len(result)%2 == 0
    return result


def exact(h, weighted):
    """Independent small rational least squares using literal run decoding."""
    n = 1 << (h-1)
    lap = [[F(0)]*(n+1) for _ in range(n)]
    raw = F(0)
    largest = 1
    for v in range(n):
        for a in (1, 2):
            w, target = [a], 0
            for j in range(h):
                color = (v >> j) & 1
                target |= (color ^ (len(w)%2)) << j
                w = [1+(color ^ (k%2)) for k, d in enumerate(w) for _ in range(d)]
            sign = 1 if target < n else -1
            delta = 2*sum(w)-3*len(w)
            den = len(w) if weighted else 1
            largest = max(largest, den)
            raw += F(delta**2, den)
            ends = ((v, 1), (target%n, -sign))
            for i, x in ends:
                for j, y in ends:
                    lap[i][j] += F(x*y, den)
                lap[i][-1] += F(x*delta, den)
    # Symmetric elimination. At each pivot subtract the exact optimal gain
    # in that coordinate from the residual sum of squares.
    value = raw
    for j, row in enumerate(lap):
        assert row[j] > 0
        value -= row[-1]**2/row[j]
        for i in range(j+1, n):
            if lap[i][j]:
                c = lap[i][j]/row[j]
                for k in range(j+1, n+1):
                    lap[i][k] -= c*row[k]
    assert value >= 0
    scale = F(PREC, 2**h)*F(2, 3)**(h if weighted else 2*h)
    return (h, weighted, largest, round(raw*scale), round(value*scale))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", help="phase_projection output, or - for standard input")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    got = []
    if args.raw == "-":
        got = certified(sys.stdin)
    elif args.raw:
        with open(args.raw) as f:
            got = certified(f)
    if args.write:
        assert len(got) == 44
        with FILE.open("w") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(HEADER)
            out.writerows(got)

    with FILE.open() as f:
        rd = csv.reader(f)
        assert tuple(next(rd)) == HEADER
        rows = [tuple(map(int, r)) for r in rd]
    assert len(rows) == 44 and got == rows[:len(got)]
    with (DATA/"moments31.csv").open() as f:
        squares = {int(r["h"]): int(r["canonical_squares"]) for r in csv.DictReader(f)}
    with (DATA/"phase_certificate.csv").open() as f:
        original = {int(r["m"]): r for r in csv.DictReader(f)}

    last = [PREC, PREC]
    moment = 0
    direct = 7 if args.extended else 5
    for j, row in enumerate(rows):
        h, weighted, largest, raw, proj = row
        assert (h, weighted) == (j//2+1, j%2) and 0 <= proj <= raw
        if h <= direct:
            assert exact(h, weighted) == row
        if weighted:
            assert raw <= last[0] and proj <= last[1]
            last = [raw, proj]
            if h in original:
                r = original[h]
                assert largest == int(r["maximum_length"])
                unit = int(r["scale"])*3**h
                value = F(int(r["rounded"]), unit)
                # One upward rounding for each occupied length.
                assert -F(1, 2*PREC) <= value-F(raw, PREC) <= F(1, 2*PREC)+F(largest, unit)
        else:
            # M_{h+1}=M_h+(1/3)R^h b, with orthogonal increments.
            assert largest == 1
            M2 = lambda k: F(squares[k]*2**k, 9**k)
            assert raw == round(PREC*9*(M2(h+1)-M2(h)))
            moment += proj
    print(f"Checked {len(rows)} projection rows, literal rational solutions through {direct}, "
          f"{len(got)} fresh residuals")
    print(f"Uncorrected and corrected physical variance at 22, {last[0]/PREC:.12g}, "
          f"{last[1]/PREC:.12g}")
    print(f"Corrected second moment at 23, {1+(1+moment/PREC)/9:.12g}")


if __name__ == "__main__":
    main()
