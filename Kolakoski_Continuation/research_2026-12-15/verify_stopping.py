#!/usr/bin/env python3
"""First-height words versus two ways to follow an ancestral site."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import accumulate, product

from canonical_cycle import circle, expand
from verify_complexity import extend
from verify_circles import height
from verify_coverage import identify


def antichain(n):
    level = [bytes(a) for a in product((1,2),repeat=2)]
    for h in range(1,n+1):
        assert len(level) == 4*3**(h-1) == len(set(level))
        if h == n:
            return level
        children = []
        for v in level:
            for c in (1,2):
                w = bytes(extend(v,c))
                if v[-1] == 1:
                    w += bytes((c if len(v)%2 == 0 else 3-c,))
                children.append(bytes((3-c,))+w)
                if v[0] == 2:
                    children.append(w)
        level = children


def check_stops(level,n):
    mass = 0
    for v in level:
        h,flag = height(v)
        assert h == n and height(v[:-1])[0] == n-1
        assert identify(v)[0] == n
        mass += 2-flag
    assert mass == 2*3**n


def row(top,n):
    # Build full circular run hierarchies. If the length is odd, first
    # repeat the entire tower to make the next layer wrap correctly.
    rows = [bytes(top)]
    for _ in range(n):
        if len(rows[-1])%2:
            rows = [a+a for a in rows]
        rows.append(bytes(expand(rows[-1])))
    return rows


def replay(rows,n,level):
    h = len(rows)-1
    top, word = rows[h-n],rows[-1]
    m,N = len(top),len(word)
    ranks = [list(accumulate(v,initial=0)) for v in rows[h-n:h]]

    def S(j,p):
        k,i = divmod(p,len(ranks[j])-1)
        return k*ranks[j][-1]+ranks[j][i]

    def letter(v,i):
        return v[i%len(v)]

    cuts = {}
    for p in range(-4,m+5):
        f = 0
        x = y = p
        z = p+2
        for j in range(n):
            f |= (x%2) << (j+1)  # Starting color here is 1.
            x = S(j,x)
            y = S(j,y)-1
            z = S(j,z-1)+2
        cuts[p] = (x,y,z,letter(top,p),f)
    assert cuts[m][0]-cuts[0][0] == cuts[m][1]-cuts[0][1] == N
    assert all(cuts[p-3][0] <= cuts[p][1] <= cuts[p][0] for p in range(m+1))
    maxsize = max(map(len,level))
    sample = word*(2+maxsize//N)
    vc, uc, sc = Counter(),Counter(),Counter()
    A,B,C,D = (defaultdict(set) for _ in range(4))
    lookup = {}
    i = -3
    for p in range(m):
        x,left,end,a,phase = cuts[p]
        b = letter(top,p+1)
        k = phase+a-1
        assert left < cuts[p+1][1] < end
        assert lookup.setdefault(k,cuts[p+1][1]-left) == cuts[p+1][1]-left
        for u in range(left,cuts[p+1][1]):
            while cuts[i+1][0] <= u:
                i += 1
            assert cuts[i][0] <= u and p-3 <= i <= p
            start = u%N
            v = sample[start:start+end-u]
            assert v in level
            addr = (cuts[i][4]+cuts[i][3]-1, u-cuts[i][0])
            shifted = (k,u-left)
            A[addr].add(v)
            B[v].add(addr)
            C[shifted].add(v)
            D[v].add((shifted,b))
            vc[v] += 1
            uc[addr] += 1
            sc[shifted] += 1
    for table, upper in ((A,7),(B,4),(C,2),(D,1)):
        assert max(map(len,table.values())) <= upper
    assert sum(vc.values()) == N == sum(uc.values()) == sum(sc.values())
    assert max(uc.values()) == max(sc.values())
    assert max(vc.values()) <= max(sc.values()) <= 2*max(vc.values())

    # Verify harmonic comparison and the finite inequalities for
    # p=infinity and p=2 using exact rational arithmetic.
    G = Fraction(N,m)
    assert G == N/sum(Fraction(z,lookup[k]) for (k,o),z in sc.items())
    assert N == G*sum(z for (k,o),z in sc.items() if o == 0)
    widths = Counter()
    for v,z in vc.items():
        widths[len(v)] += z
    R = N/sum(Fraction(c,l) for l,c in widths.items())
    assert G/(4*(n+4)) <= R <= G*(2*15*(7*(n+1)+1))
    dist = Counter(map(len,level))
    for t in (-3,-1,0,1,2,3):
        Z = sum(c*Fraction(l)**(t-1) for l,c in dist.items())
        assert N*R**(t-1) <= max(vc.values())*Z
        if t != 0:
            assert N*N*R**(t-1) <= sum(a*a for a in vc.values())*Z
    return N,len(vc),tuple(max(map(len,q.values())) for q in (A,B,C,D))


def sharp():
    from bisect import bisect_right
    from verify_observations import word_and_integral

    w, ranks = word_and_integral(7000)

    def pair(i):
        # Find the ordinary address from the actual containing runs.
        # Independently read the shortest prefix by testing all lengths.
        r = i
        for _ in range(5):
            r = bisect_right(ranks,r)-1
        k = w[r]-1
        for j in range(5):
            k += (1-r%2) << (j+1)
            r = ranks[r]
        v = next(bytes(w[i:i+m]) for m in range(1,3*64+1)
                 if height(w[i:i+m])[0] == 6)
        return (k,i-r),v

    a = [pair(i) for i in (426,508,1000,1367,1822,4904,6183)]
    b = [pair(i) for i in (22,893,2176,3251)]
    assert {k for k,v in a} == {(59,13)} and len(set(a)) == 7
    assert {v for k,v in b} == {bytes(map(int,"212211211212212211212212112112212211"))}
    assert {k for k,v in b} == {(46,0),(49,7),(11,4),(12,5)}


def shorter():
    # Use the ternary decisions themselves to recognize the first
    # prefix with height n and terminal length one.
    from bisect import bisect_right
    from predict import Predictor
    from verify_observations import word_and_integral

    w,S = word_and_integral(112000)
    def pair(i):
        a = i
        for _ in range(7):
            a = bisect_right(S,a)-1
        f = w[a]-1
        for j in range(7):
            f += (1-a%2) << (j+1)
            a = S[a]
        pred = Predictor()
        r = i
        while pred.height < 7 or pred.terminal != 1:
            pred.push(w[r])
            r += 1
        assert pred.height == 7
        return (f,i-a),bytes(w[i:r])

    a = [pair(i) for i in (2060,18494,42631,47600,111758)]
    b = [pair(i) for i in (3882,8799,16925,42631,46436)]
    assert {k for k,v in a} == {(247,31)} and len(set(a)) == 5
    assert len({v for k,v in b}) == 1 and len(set(b)) == 5
    assert len(a[2][1]) == 68 and a[2] == b[3]


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--extended",action="store_true")
    args = cli.parse_args()
    sharp()
    shorter()
    last = 8 if args.extended else 5
    # The starts at the top of each test must have no triples.
    tests = [row(top,last) for top in (b"\x02\x01",b"\x02\x02\x01",
                                        b"\x02\x01\x01",b"\x01\x02\x02\x01")]
    tests.append(row(circle(3),last))
    entry = 0
    total = 0
    peak = (0,)*4
    for n in range(last+1):
        level = sorted(antichain(n+1))
        check_stops(level,n+1)
        entry += len(level)
        chosen = set(level)
        for table in tests:
            count,seen,hi = replay(table,n,chosen)
            total += count
            assert seen <= len(chosen)
            peak = tuple(map(max,zip(peak,hi)))
    if args.extended:
        assert peak == (7,4,2,1)
    print(f"Checked {entry:,} stopping words through height {last+1}, "
          f"{total:,} marked sites, maximum fiber sizes {peak}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
