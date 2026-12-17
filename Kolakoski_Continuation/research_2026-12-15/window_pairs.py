#!/usr/bin/env python3
"""Exact quadratic word statistics, including recurrence and Pearson's statistic."""
import argparse
import gzip
from collections import Counter
from itertools import groupby
from pathlib import Path

from verify_complexity import DATA, compare, rows
from verify_coverage import integers, word_and_integral
from window_law import unpack as law, from_file, tv

RAW = "length,predicted,raw_W,mixed_W,weighted_W,raw_K,mixed_K,weighted_K"
DIFF = ("length,d2_predicted,d2_raw_W,d2_mixed_W,d2_weighted_W,"
        "d2_change_raw,d2_change_mixed,d2_change_weighted")
SAMPLE = ("N,word,length,windows,smooth,ordered_equal,predicted,raw,mixed,weighted,"
          "pearson_num,pearson_den,relative_pearson_x1e12,relative_l2_x1e12,"
          "relative_matches_x1e12")


def pack(path, target):
    with gzip.GzipFile(str(target), "wb", mtime=0, compresslevel=6) as dst:
        dst.write((DIFF+"\n").encode())
        last = slope = [0]*7
        for i, *a in integers(path, RAW):
            for j in range(4, 7):
                a[j] -= a[j-3]
            first = [v-u for v, u in zip(a, last)]
            delta = [v-u for v, u in zip(first, slope)]
            dst.write((",".join(map(str, (i, *delta)))+"\n").encode())
            last, slope = a, first


def unpack(path):
    slope, a = [0]*7, [0]*7
    for n, (i, *d) in enumerate(integers(path, DIFF), 1):
        assert i == n and len(d) == 7
        for j in range(7):
            slope[j] += d[j]
            a[j] += slope[j]
        yield (i, *a[:4], *(a[j]+a[j-3] for j in range(4, 7)))


def literal(n, bound):
    D = 2*3**n
    w = bytes(word_and_integral(D)[0][:D])
    levels = [{b"": D}]
    for m in range(1, bound+1):
        current = {}
        for v in levels[-1]:
            for a in (1, 2):
                z = v+bytes([a])
                if m == 1:
                    current[z] = D//2
                    continue
                r = bytes(sum(1 for _ in g) for _, g in groupby(z))
                if max(r) <= 2:
                    der = r[int(r[0] == 1):len(r)-int(r[-1] == 1)]
                    e = levels[len(der)].get(der, 0)
                    if e:
                        assert e % 3 == 0
                        current[z] = e//3
        levels.append(current)
        ans = [m, sum(e*e for e in current.values())]
        for word in (w, b"\1"+w[:-1]):
            cnt = Counter(word[i:i+m] for i in range(D+1-m))
            assert cnt.keys() <= current.keys()
            ans.extend((sum(c*c for c in cnt.values()),
                        sum(c*current[v] for v, c in cnt.items()),
                        sum(c*c*(D//current[v]) for v, c in cnt.items())))
        yield tuple(ans)


def predicted(data, n, bound):
    """Z = sum of (D rho)^2, independently via the two padded trees."""
    D = 2*3**n
    delta = [0]*(bound+2)
    delta[2] = -8*(D//6)**2
    for name, shift, scale in (("strong", 2, 10), ("single", 1, 2)):
        weight = [scale*9**(n-j-shift) for j in range(n+1-shift)]
        for j, m, count in integers(data/(name+"_hist.csv.gz"), "j,length,words"):
            if j >= len(weight):
                assert m+2 > bound
                break
            if m+2 <= bound:
                delta[m+2] += count*weight[j]
    total, change = D**2//2, 0
    for i in range(1, bound+1):
        change += delta[i]
        total += change
        yield total


def analyze(n, item, support, k):
    i, z = item[:2]
    u, v, p = item[2+3*k:5+3*k]
    D = 2*3**n
    M = D+1-i
    assert z < D**2 and u >= M and u % 2 == M % 2 and v*v <= u*z
    a = p-M*M
    b = D*D*u-2*D*M*v+M*M*z
    assert 0 <= a <= M*(16*D-M) and b >= 0 and (a == 0) == (b == 0)
    assert D*a <= b <= (D*D//2)*a
    scale = 10**12
    return (n, "WK"[k], i, M, support, u-M, z, u, v, p, a, M,
            scale*a//(M*(support-1)), scale*b//(M*(D*D-z)),
            scale*(u-M)*D*D//(M*(M-1)*z))


def run(data, n, source, other, write, check, direct):
    D = 2*3**n
    r = next(r for r in rows(data/"coverage.csv") if int(r["N"]) == n)
    cap, first = int(r["exact_through"]), int(r["first_missing"])
    histogram = predicted(data, n, cap)
    wanted = {first, first-1, cap, *range(1, 13)}
    wanted.update(int(v["minimum"])+1 for v in rows(data/"strong_levels.csv"))
    wanted.update(x*10**j for j in range(7) for x in range(1, 11))
    if direct:
        assert n <= 12
        brute = literal(n, direct)
    out, prev = [], [0, 0]
    # Last exception to a proposed precision, computed by cross multiplication.
    limits = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000,
              20000, 50000, 100000, 200000, 500000, 1000000]
    fails = [[0]*len(limits) for _ in range(2)]
    last = 0
    for item, group, z in zip(source, other, histogram, strict=True):
        i = item[0]
        assert i == group[0] == last+1 and z == item[1]
        if direct and i <= direct:
            assert item == next(brute)
        last = i
        M = D+1-i
        assert abs(item[2]-item[5]) <= 32*D and abs(item[3]-item[6]) <= D
        assert abs(item[4]-item[7]) <= 32*D
        for k in range(2):
            r = analyze(n, item, group[1], k)
            p = r[9]
            assert p >= prev[k]-32*D
            prev[k] = p
            info = group[2+4*k:6+4*k]
            missing, mass = info[:2]
            assert (group[1]-missing)*r[7] >= M*M
            assert p*(D-mass) >= D*M*M
            num, _ = tv(D, i, info)
            assert 4*num*num <= (p-M*M)*D*D
            d = M*(group[1]-1)
            error = abs(p-M*M-d)
            if error:
                for ix in range(len(limits)-1, -1, -1):
                    if error*limits[ix] <= d:
                        break
                    fails[k][ix] = i
            if i in wanted:
                out.append(r)
    assert last == cap
    if check:
        compare(data/"window_pairs.csv", SAMPLE, out, write)
        compare(data/"pearson_intervals.csv", "N,word,relative_tolerance_den,last_failure,through",
                [(n, name, d, bad, cap) for name, group in zip("WK", fails)
                 for d, bad in zip(limits, group)], write)
    print(f"D_{n}, exact quadratic identities for {last:,} window lengths, both conventions")
    print("Last length ratios x 10^12 (Pearson, squared Euclidean, matches)", *out[-1][-3:])


def main(args):
    data = args.data
    packed = data/"window_pairs.csv.gz"
    if args.raw:
        n = args.N
        prefix = args.raw/str(n)
        path = prefix.with_suffix(".pairs")
        source = integers(path, RAW)
        other = from_file(prefix.with_suffix(".law"))
        if args.write:
            assert n == int(next(rows(data/"window_levels.csv"))["N"])
            pack(path, packed)

            def both():
                for a, b in zip(unpack(packed), integers(path, RAW), strict=True):
                    assert a == b
                    yield a
            source = both()
    else:
        n = int(next(rows(data/"window_levels.csv"))["N"])
        source = unpack(packed)
        other = law(data/"window_law.csv.gz")
    if args.export:
        print(RAW)
        for row in source:
            print(*row, sep=",")
    elif args.length:
        print(SAMPLE)
        wanted = set(args.length)
        for r, v in zip(source, other, strict=True):
            if r[0] in wanted:
                for k in (0, 1):
                    print(*analyze(n, r, v[1], k), sep=",")
                wanted.remove(r[0])
                if not wanted:
                    break
        if wanted:
            raise SystemExit(f"lengths outside the measured range: {sorted(wanted)}")
    else:
        run(data, n, source, other, args.write, not args.raw or args.write, args.direct)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("remove -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--N", type=int, default=33)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--direct", type=int, default=0)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--length", type=int, nargs="+")
    parser.add_argument("--export", action="store_true")
    main(parser.parse_args())
