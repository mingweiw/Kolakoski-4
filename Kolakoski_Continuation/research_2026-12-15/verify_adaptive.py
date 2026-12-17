#!/usr/bin/env python3
"""Check exact joint adaptive counts. The independent test moves each window by one digit."""
from argparse import ArgumentParser
from array import array
from collections import Counter, defaultdict
from csv import DictReader, reader, writer
from pathlib import Path
from verify_harmonic import trits, size, DATA

HEADER = "word,N,d1,d2,d3,d4,k0,k1,k2,sites"
STATS = "word,N,sites,full,any,short_top,short_any,fixed1,both1,fixed2,move_d2,move_k2,both2,small2,small3,small4"


def short(k):
    return (size(k)*4000**k+4547**k-1)//4547**k


def isolated(keys, cells, length):
    # An address occurring once has the xor of its positions equal to
    # that sole position. Only the outgoing and incoming codes can gain
    # a new isolated site when the window moves right by one.
    counts = array("I", [0])*cells
    xor = array("I", [0])*cells
    for x in range(length):
        k = keys[x]
        counts[k] += 1
        xor[k] ^= x
    result = bytearray(len(keys))
    for z in range(cells):
        if counts[z] == 1:
            result[xor[z]] = 1
    for x in range(length,len(keys)):
        a,b = keys[x-length],keys[x]
        counts[a] -= 1
        xor[a] ^= x-length
        counts[b] += 1
        xor[b] ^= x
        if counts[a] == 1:
            result[xor[a]] = 1
        if counts[b] == 1:
            result[xor[b]] = 1
    return result


def direct(word, N):
    n = size(N)
    low = N//2-2
    w,t = trits(word,n)
    parent = array("I")
    j = 0
    for v in t:
        parent.append(j)
        j += v != 1
    codes = array("I", (v-1 for v in w))
    where = array("I",range(n))
    scores = [bytearray(n) for _ in range(4)]
    locals_ = []
    for h in range(1,N+1):
        d = size(h)
        for x,y in enumerate(where):
            codes[x] = 3*codes[x]+t[y]
            where[x] = parent[y]
        if low <= h <= low+2:
            full = isolated(codes,d,d)
            weak = isolated(codes,d,short(h))
            assert all(not a or b for a,b in zip(full,weak))
            locals_.append(bytearray(a+b for a,b in zip(full,weak)))
        if h >= 2*low:
            cnt = array("I",[0])*d
            for z in codes:
                cnt[z] += 1
            for x,z in enumerate(codes):
                m = d*cnt[z]
                for M in range(1,5):
                    if m <= M*n:
                        scores[M-1][x] = h-2*low+1
    return Counter(zip(*scores,*locals_))


def summary(word,N,counts,harmonic):
    u = N-2*(N//2-2)+1
    assert sum(counts.values()) == size(N)
    assert all(0 <= a <= b <= c <= d <= u and all(0 <= t <= 2 for t in s)
               and len(s) == 3 and m > 0 for (a,b,c,d,*s),m in counts.items())
    if (word,N,N) in harmonic:
        hist = harmonic[word,N,N]
        for g in range(4):
            assert sum(m for key,m in counts.items() if key[g] == u) == sum(hist[:g+1])
    for j in range(3):
        k = N//2-2+j
        if (word,N,k) in harmonic:
            assert sum(m for key,m in counts.items() if key[4+j] == 2) >= harmonic[word,N,k][0]
    s = [0]*13
    for (a,b,c,d,*k),m in counts.items():
        need = next((2*j+1 for j,t in enumerate(k) if t == 2),u+1)
        weak = next((2*j+1 for j,t in enumerate(k) if t >= 1),u+1)
        top = k[-1] == 2
        v = [top,need<=u,k[-1]>=1,weak<=u,top and a==u,a>=need,
             top and b==u,top and b>=5,need<=u and b==u,b>=need,
             b>=weak,c>=weak,d>=weak]
        assert len(v)==len(s)
        for i,ok in enumerate(v):
            if ok:
                s[i]+=m
    return (word,N,size(N),*s)


def write_or_check(path,heading,rows,write):
    if write:
        with path.open("w",newline="") as f:
            w = writer(f,lineterminator="\n")
            w.writerow(heading.split(","))
            w.writerows(rows)
    with path.open(newline="") as f:
        r = reader(f)
        assert next(r) == heading.split(",")
        assert list(r) == [list(map(str,t)) for t in rows]


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int)
    p.add_argument("--input",type=Path,help="Directory with W6.csv, K6.csv, etc. from adaptive_scan")
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    a = p.parse_args()
    assert not a.write or (a.input and a.through)
    assert not a.input or a.write
    with (DATA.parent/"adaptive_scan.cpp").open() as f:
        src = f.read().split("i64 small[] = {")[1].split("}")[0]
        assert list(map(int,src.split(","))) == [short(k) for k in range(17)]
    harmonic = {}
    with (DATA/"harmonic.csv").open() as f:
        for r in DictReader(f):
            harmonic[r["word"],int(r["N"]),int(r["h"])] = list(map(int,r["site_histogram"].split()))
    path = a.out/"adaptive.csv"
    by_word = defaultdict(Counter)
    def load(files):
        for word,N,x,y,z,t,v,w,u,m in files:
            b = by_word[word,int(N)]
            key = tuple(map(int,(x,y,z,t,v,w,u)))
            assert key not in b
            b[key] = int(m)
    if a.write:
        for N in range(6,a.through+1):
            for word in "WK":
                with (a.input/f"{word}{N}.csv").open() as f:
                    load(reader(f))
                assert by_word[word,N]
    else:
        with path.open() as f:
            it = reader(f)
            assert next(it) == HEADER.split(",")
            load(it)
        if a.through is None:
            a.through = max(N for _,N in by_word)
    all_rows,stats = [],[]
    raw = 0
    for N in range(6,a.through+1):
        for word in "WK":
            b = by_word[word,N]
            stats.append(summary(word,N,b,harmonic))
            if N <= (12 if a.extended else 10):
                assert b == direct(word,N), (word,N)
                raw += size(N)
            for key,m in sorted(b.items(),key=lambda q: q[0][::-1]):
                all_rows.append((word,N,*key,m))
    assert len(by_word)==2*(a.through-5)
    write_or_check(path,HEADER,all_rows,a.write)
    write_or_check(a.out/"adaptive_summary.csv",STATS,stats,a.write)
    print(f"Both starts through {a.through}, {len(all_rows)} nonzero cells. Tested {raw:,} sites by sliding every window.")
    print(STATS)
    for s in stats[-4:]:
        print(*s,sep=",")


if __name__=="__main__":
    main()
