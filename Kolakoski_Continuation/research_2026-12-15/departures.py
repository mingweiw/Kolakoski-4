#!/usr/bin/env python3
"""Find the last prefix outside a closed rational band about 1/2."""
import argparse
from fractions import Fraction as F
from math import ceil

from prefix_envelope import branches
from verify_complexity import DATA, compare, extend, rows

Q = 32029
COARSE = 8191
QUERIES = (2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, COARSE, 8192,
           10000, 12500, 16000, 20000, 25000, 30000, 32000, Q)


def boundary(i):
    return 2*3**i


def read_records(literal):
    order = []
    records = {(w, s): [] for w in "WK" for s in (-1, 1)}
    for row in rows(DATA/"prefix_records.csv"):
        w, s = row["word"], int(row["side"])
        n, z = int(row["length"]), int(row["excess"])
        assert 1 <= n <= boundary(15)+(w == "K") and (n-z) % 2 == 0
        assert 0 < s*z <= n and s*z*Q > n
        group = records[w, s]
        if group:
            a, b = group[-1]
            assert n < a and abs(b-z) <= a-n and s*(z*a-b*n) > 0
        group.append((n, z))
        order.append((w, s, n, z))
    assert all(records.values())
    if literal:
        # Uncompressed expansion. Check the complete record lists including ties.
        word = b"\2"
        while len(word) < boundary(15):
            word = extend(word, 2)
        word = word[:boundary(15)]
        expected = []
        for w, digits in (("W", word), ("K", b"\1"+word)):
            z = 2*digits.count(2)-len(digits)
            low, high, j, k = -1, 1, Q, Q
            for n in range(len(digits), 0, -1):
                if z*j < low*n:
                    low, j = z, n
                    expected.append((w, -1, n, z))
                elif z*k > high*n:
                    high, k = z, n
                    expected.append((w, 1, n, z))
                z -= 2*digits[n-1]-3
            assert z == 0
        assert order == expected
        print(f"Both uncompressed scans reproduce all {len(order)} records.", flush=True)
    return records


def last(records, w, s, radius):
    # Decreasing lengths. A tie is represented only by the latest occurrence.
    for n, z in records[w, s]:
        if s*z*radius.denominator > 2*n*radius.numerator:
            return n, z
    return 0, 0


def answers(records, radius):
    for w in "WK":
        n, z = last(records, w, -1, radius)
        m, y = last(records, w, +1, radius)
        yield w, n, z, m, y, max(n, m)+1


def prefix_tests(q, end=33):
    x = F(1, q)
    peak = 0
    tests = []
    prefix = list(rows(DATA/"prefix.csv"))
    assert len(prefix) > end
    for i, r in enumerate(prefix[:end+1]):
        assert int(r["N"]) == i and int(r["end"]) == boundary(i)
        peak = max(peak, -int(r["min_sum"]), int(r["max_sum"]))
        if i < 16:
            continue
        ratio = max(-F(int(r["min_ratio_sum"]), int(r["min_ratio_at"])),
                    F(int(r["max_ratio_sum"]), int(r["max_ratio_at"])))
        limit = ratio + F(1, boundary(i-1))
        assert limit <= x
        cap = 5*peak+1
        if i >= 20:
            assert cap <= boundary(i-1)*x
        tests.append((i, boundary(i-1), boundary(i), ceil(limit*10**15),
                      peak, cap if i >= 20 else "", boundary(i-1)//q))
    return tests


def base_slope():
    items = [r for r in rows(DATA/"slope_summary.csv") if int(r["h"]) == 28]
    r, = items
    q, c = int(r["q"]), int(r["interval_error_xq"])
    assert q == 8192 and c == 25151710
    # |D(m)| + 1 <= m / COARSE at every m >= boundary(24).
    assert F(boundary(24)+c, q)+1 <= F(boundary(24), COARSE)
    return q, c


def inductive_test(peak):
    h, q, toll = 33, 32000, 1939030
    x, b = F(1, Q), F(toll, q)
    assert peak > 0
    base_q, c = base_slope()
    tile, = (r for r in rows(DATA/"tile_bounds.csv") if int(r["h"]) == 30)
    gap = 2**(h+1-30)*int(tile["max_length"])
    assert gap == 6288848
    assert ((3+x)/2)**(h+1)*boundary(19) < boundary(33)
    f = list(branches(x, h, b))
    assert max(f) == f[1] == b/(3*((3-x)/2)**h)
    slack = (x-max(f))*boundary(33)
    error = F(peak, q)+3+5*F(gap+c, base_q)+1
    assert ceil(error) < int(slack)
    return (h, q, toll, peak, Q, gap, int(slack), ceil(error))


def main(args):
    q = COARSE if args.elementary else Q
    radius = args.radius if args.radius is not None else F(1, 2*q)
    if radius < F(1, 2*q):
        raise SystemExit(f"This proof needs radius >= 1/{2*q}.")
    base_slope()
    tests = prefix_tests(q, 24 if args.elementary else 33)
    if not args.elementary:
        stack, = (r for r in rows(DATA/"fixed_summary.csv")
                  if r["mode"] == "stack_fixed" and int(r["h"]) == 33)
        assert (int(stack["q"]), int(stack["toll"]), int(stack["roots"])) == (32000, 1939030, 2**33)
        test = inductive_test(int(stack["max_charge"]))
        compare(DATA/"tail_proof.csv", "h,q,toll,peak,target_q,gap,slack_floor,error_ceil",
                [test], args.write)
        compare(DATA/"tail_base.csv", "N,start,end,prefix_bound_x1e15,peak,G_plus_one,allowed",
                tests, args.write)
    records = read_records(args.literal)
    if not args.elementary:
        table = [(k, *row) for k in QUERIES for row in answers(records, F(1, 2*k))]
        compare(DATA/"last_exceptions.csv",
                "q,word,last_below,excess_below,last_above,excess_above,first_safe", table, args.write)
    for w, n, z, m, y, start in answers(records, radius):
        print(f"{w}: radius {radius}, last below {n} (D={z}), last above {m} (D={y}), "
              f"first safe length {start}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--literal", action="store_true", help="recompute records by direct expansion")
    cli.add_argument("--elementary", action="store_true", help="use only the height-28 tail")
    cli.add_argument("--radius", type=F, help="absolute frequency error, e.g. 1/10000")
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args())
