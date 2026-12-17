#!/usr/bin/env python3
"""Integer enclosures for two prediction gains and physical square-root errors."""
import argparse
from collections import Counter, defaultdict
import gzip
from itertools import groupby
from math import isqrt
from pathlib import Path

from dyadic import HEADER
from verify_clocks import labels, literal
from verify_complexity import DATA, compare, rows
from verify_coverage import integers, tile
from verify_split_information import B, add, div, f, fixed, ln, mul


HIST = "N,height,count,ones,twos,phase,output,remainder,length,child,digit,repeat"
OUT = ("N,height,t,T,digit_score,repeat_score,digit_gain,repeat_gain,three_gain,"
       "root_error,physical_error")
HFILE = "phase_histogram.csv.gz"
SCALE = 10**9


def items(stream):
    assert stream.readline().strip() == HIST
    for line in stream:
        yield tuple(map(int,line.split(",")))


def generate(path, top):
    for h in range(1,top+1):
        with (path/f"{h}.hist").open() as src:
            yield from items(src)


def independent(n):
    # Use the ordinary letters at both ends of the expansion. Measure the
    # two kinds of repeat using adjacent letters, never a transferred phase.
    t = 1 << n
    w,s = literal(t+2,n-4)
    T = s[t]
    for h in range(n-4,0,-1):
        m = 1 << h
        y,x,c,a = ([0]*m for _ in range(4))
        for k,v in enumerate(labels(s,t,h)):
            (x if w[k]==2 else y)[v] += 1
        for k,v in enumerate(labels(s,T,h-1)):
            i = 2*v+w[k]-1
            c[i] += 1
            a[i] += w[k+1]==w[k]
        assert x==a
        z = defaultdict(lambda:[0]*9)
        for i in range(m):
            u,v,b = y[i],x[i],c[i]
            z[u][0] += 1
            z[v][1] += 1
            z[u+v][2] += 1
            z[b][3] += 1
            z[b-v][4] += 1
            z[u][5] += tile(h,2*i)[0]
            z[v][5] += tile(h,2*i+1)[0]
            z[b][6] += tile(h-1,i)[0]
            z[u+v][7] += (u-v)**2
            z[b][8] += (3*v-b)**2
        yield h,[(n,h,k,*z[k]) for k in sorted(z)]


def enclose(interval):
    # Every displayed integer d represents [d,d+1] in units of 10^-9.
    lo,hi = interval
    a = max(0,lo*SCALE//B)
    assert lo<=hi and hi>=0
    if a and a*B==lo*SCALE:
        assert hi*SCALE<=(a+1)*B
    if hi*SCALE>(a+1)*B:
        # An exact integral answer may lie on a rounding boundary.
        # In the rational case use exact division in ratio() instead.
        raise AssertionError((a,lo,hi))
    return a


def ratio(data,index):
    lo = hi = 0
    for row in data:
        k,u = row[2],row[index]
        if k:
            q,r = divmod(u*B,k)
            lo += q
            hi += q+bool(r)
        else:
            assert u==0
    if hi*SCALE>(lo*SCALE//B+1)*B:
        from fractions import Fraction as Q
        return int(SCALE*sum(Q(r[index],r[2]) for r in data if r[2]))
    return enclose((lo,hi))


def stats(n,h,data,base,skew):
    m = 1<<h
    t,T,end,A,Z = base[2:7]
    assert t==1<<n and 1<=h<=n-4 and len(data)>0
    mean = t//(2*m)
    assert [r[2] for r in data]==sorted(set(r[2] for r in data))
    # Moments of the seven count histograms, including the length tilts.
    values = [[0]*7 for _ in range(3)]
    change = Counter()
    if end!=m-1:
        change[A] -= 1
        change[A-1] += 1
        change[Z] -= 1
        change[Z+1] += 1
    entropy = [fixed(0)]*5
    root,tilted = fixed(0),fixed(0)
    totalD = totalG = l1 = 0
    for row in data:
        assert len(row)==12 and min(row)>=0 and row[:2]==(n,h)
        k,y,x,z,c,b,l,w,D,G = row[2:]
        assert y+x+z+c+b>0 and b-z==change.pop(k,0)
        assert l>=y+x and w>=c
        assert z*k*k>=D and c*4*k*k>=G
        for j,num in enumerate((y,x,z,c,b,l,w)):
            values[0][j] += num
            values[1][j] += num*k
            values[2][j] += num*k*k
            if j<5 and num:
                entropy[j] = add(entropy[j],mul(f(k),num))
        l1 += l*abs(k-mean)
        totalD += D
        totalG += G
        arg = k*mean*B*B
        d = isqrt(arg)
        r = (k+mean)*B-2*d
        term = r-2*int(d*d!=arg),r
        root = add(root,mul(term,y+x))
        tilted = add(tilted,mul(term,l))
    assert not any(change.values())
    assert values[0]==[m]*5+[2*3**h,2*3**(h-1)]
    assert values[1]==[2*t-T,T-t,t,T,t,base[15],base[15]]
    yy,xx,zz,cc,bb,ww,vv = values[2]
    assert zz==base[7] and cc==base[9]
    assert yy+xx==base[14] and ww==base[16] and vv==base[-1] and l1==base[17]
    assert bb==zz-2*int(skew["edge_correction"])
    assert totalD==int(skew["D"]) and totalG==int(skew["G"])
    # The third gain is one split into three possibilities at the output.
    Y,X,S,C,E = entropy
    I = add(X,Y,mul(S,-1),mul(ln(2),t))
    K = add(X,E,mul(C,-1),mul(ln(3),T),mul(ln(2),-t))
    tri = add(mul(X,2),Y,mul(C,-1),mul(ln(3),T))
    # Compare the two gain sums via the exact change at the two endpoints.
    edge = add(f(A-1),f(Z+1),mul(f(A),-1),mul(f(Z),-1)) if end!=m-1 else fixed(0)
    interval = add(I,K,mul(tri,-1),mul(edge,-1))
    assert interval[0]<=0<=interval[1]
    if not totalD:
        assert I[0]<=0<=I[1]
    if not totalG:
        assert K[0]<=0<=K[1]
    ig,kg,three = map(enclose,(I,K,tri))
    digit,repeat = ratio(data,10),ratio(data,11)
    assert digit<=2*(ig+1) and ig<=digit+1
    assert 2*repeat<=9*(kg+1) and 2*kg<=repeat+1
    return (n,h,t,T,digit,repeat,ig,kg,three,enclose(root),
            enclose(div(mul(tilted,1<<h),3**h)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",type=Path)
    parser.add_argument("--top",type=int)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--extended",action="store_true")
    args = parser.parse_args()
    assert bool(args.top)==bool(args.raw)
    name = args.data/HFILE
    if args.raw:
        assert 1<=args.top<=31
        if args.write:
            with name.open("wb") as raw:
                with gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0,compresslevel=6) as gz:
                    gz.write((HIST+"\n").encode())
                    for row in generate(args.raw,args.top):
                        gz.write((",".join(map(str,row))+"\n").encode())
        else:
            with gzip.open(name,"rt") as gz:
                assert all(a==b for a,b in strict_pairs(generate(args.raw,args.top),items(gz)))
    base = {(r[0],r[1]):r for r in integers(DATA/"dyadic.csv",HEADER)}
    skew = {(int(r["N"]),int(r["height"])):r for r in rows(DATA/"skew_balance.csv")}
    through = 13 if args.extended else 11
    out=[]
    total=examples=0
    with gzip.open(name,"rt") as gz:
        for n,all_n in groupby(items(gz),lambda v:v[0]):
            direct = dict(independent(n)) if n<=through else {}
            for h,tab in groupby(all_n,lambda v:v[1]):
                data = list(tab)
                total+=len(data)
                if direct:
                    assert data==direct[h]
                    examples+=len(data)
                out.append(stats(n,h,data,base[n,h],skew[n,h]))
    top=out[-1][0]-4
    assert [r[:2] for r in out]==[(n,h) for n in range(5,top+5) for h in range(n-4,0,-1)]
    if args.top:
        assert top==args.top
    compare(args.data/"forecast.csv",OUT,out,args.write)
    print("Verified",total,"histogram rows and",len(out),"pairs of gains, through 2^"+str(top+4))
    print("Literal comparisons on",examples,"histogram rows")
    print("Largest N at its highest list length",out[-top])
    for j in (6,7,9,10):
        print(OUT.split(",")[j],"max per phase",max((r[j]/(1<<r[1])/SCALE,r[0],r[1]) for r in out))


def strict_pairs(a,b):
    from itertools import zip_longest
    return zip_longest(a,b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
