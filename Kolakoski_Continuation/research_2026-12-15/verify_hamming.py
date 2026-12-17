#!/usr/bin/env python3
"""Walsh power by order and exact Hamming distances of parity lists in W."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb,isqrt
from pathlib import Path
import csv
from verify_complexity import DATA,compare,rows
from verify_observations import word_and_integral

HEAD="N,highest,digit,order,squares,peak,mask"
DIST="N,height,digit,distance,ordered_pairs"
STATS=("N,digit,sites,zero,two,neighbor_energy,neighbor_den,"
       "shell,pairs,shell_den,first_power,second_power")
Q2=Q(2,5)


def read(path):
    with path.open() as f:
        it=csv.reader(f)
        assert next(it)==HEAD.split(",")
        return [tuple(map(int,r)) for r in it]


@lru_cache(None)
def K(h,j,d):
    return sum((-1)**i*comb(j,i)*comb(h-j,d-i)
               for i in range(max(0,d-h+j),1+min(j,d)))


def estimate(H):
    # H_2(3/20)+H_2(1/7)>6/5, using only integer arithmetic.
    assert 20**140*7**140 > 2**168*(3**3*17**17)**7*6**120
    for h in range(2,H+1):
        d=2*((3*h)//40)
        c=comb(h,d)
        row=[Q(K(h,j,d),c) for j in range(h+1)]
        assert row==row[::-1] and row[0]==1
        assert sum(comb(h,j)*t*t for j,t in enumerate(row))==Q(2**h,c)
        for j,t in enumerate(row):
            if j+1<=h:
                assert (h-j)*row[j+1]==(h-2*d)*t-j*row[j-1]
            if j<=h//7+1:
                assert t>=Q2**j
            if t<0:
                assert t*t*c*comb(h,(h+6)//7)<=2**h
    print("Checked binomial constants and even-distance bounds through",H,flush=True)


def direct(N):
    # All unordered masks by their actual parity signs, then all ordered
    # pairs of positions by direct comparison. No fast transform here.
    t=1<<N
    end=t
    for _ in range(N):
        end=(5*end+2)//3
    w,s=word_and_integral(end+8)
    keys=[]
    for i in range(t):
        x=i
        f=0
        for h in range(N):
            f|=(x%2)<<h
            x=s[x]
        keys.append(f)
    raw,dist={},{}
    for d in range(3):
        a=[v for i,v in enumerate(keys) if not d or w[i]==d]
        for x in range(t):
            y=abs(sum(1-2*((f&x).bit_count()%2) for f in a))
            k=N,x.bit_length(),d,x.bit_count()
            sm,m,j=raw.get(k,(0,0,0))
            raw[k]=(sm+y*y,y,x) if y>m else (sm+y*y,m,j)
        pairs=Counter((x^y).bit_count() for x in a for y in a)
        for j in range(N+1):
            dist[N,N,d,j]=pairs[j]
    return raw,dist


def check(allrows,top,verbose):
    # Cross-check the projected spectra with the separate dyadic traversal.
    old={(int(v["N"]),int(v["height"])):v for v in rows(DATA/"dyadic.csv")}
    idx=iter(allrows)
    dist={}
    summary=[]
    for n in range(2,top+1):
        direct_rows,actual=direct(n) if n<=(11 if verbose else 8) else ({},{})
        spectra=[[0]*(n+1) for _ in range(3)]
        for h in range(n+1):
            for d in range(3):
                s=spectra[d]
                for j in range(int(h>0),h+1):
                    row=next(idx)
                    assert row[:4]==(n,h,d,j)
                    z,m,x=row[4:]
                    if direct_rows:
                        assert direct_rows[row[:4]]==row[4:]
                    if m:
                        assert x.bit_length()==h and x.bit_count()==j
                    else:
                        assert x==0
                    if not j:
                        assert m and m*m==z
                    else:
                        assert m*m<=z<=m*m*comb(h-1,j-1)
                    s[j]+=z
                t=isqrt(s[0])
                assert t*t==s[0]
                if not h:
                    continue
                prev=0
                for l in range(h+1):
                    q,r=divmod(sum(s[k]*K(h,k,l) for k in range(h+1)),1<<h)
                    assert r==0 and q>=0 and (q-t*int(l==0))%2==0
                    dist[n,h,d,l]=q
                    prev+=q
                assert prev==t*t
                if h<n:
                    continue
                zero,two=dist[n,h,d,0],dist[n,h,d,2]
                f=2*((3*n)//40)
                pairs=dist[n,h,d,f]
                numerator=(n*zero+2*two)*2**n
                denominator=t*t*n*n
                assert numerator==sum((n-2*j)**2*z for j,z in enumerate(s))
                assert numerator>=denominator
                for k in range((n-1)//2+1):
                    assert sum(s[1:k+1])*(n-2*k)**2<=numerator-denominator
                summary.append((n,d,t,zero,two,numerator-denominator,denominator,f,
                                pairs,t*t*comb(n,f),s[1],s[2]))
            assert spectra[0][0]==1<<(2*n)
            if not h:
                continue
            a,b,c=[dist[n,h,d,0] for d in range(3)]
            if h<=n-4:
                r=old[n,h]
                assert a==int(r["raw_square"])
                assert b+c==int(r["joint_square"])
                assert 2*a-b+2*c==int(r["weighted_square"])
            if h>1:
                for d in range(3):
                    assert dist[n,h,d,0]<=dist[n,h-1,d,0]<=2*dist[n,h,d,0]
        assert all(dist[k]==v for k,v in actual.items())
        if n>=16:
            _,_,t,z,p,x,y,f,r,l,_,_=summary[-3]
            print(n, f"equal {z/t:.7f} two {2*p/t/n/(n-1):.8f} excess {x/y:.8f}",
                  f"at {f}: {r*t/l:.10f}",flush=True)
    assert next(idx,None) is None
    return [(*k,v) for k,v in sorted(dist.items())],summary


PRODUCTS=("N,digit,sites,triple_sum,triple_excess,denominator,uniform_excess_num,"
          "equal_cost,third_cost,weighted_equal,weighted_third")


def products(raw,distances,top):
    by={(n,h,d,k):value for n,h,d,k,value in distances}
    powers=Counter()
    for n,h,d,j,y,*_ in raw:
        powers[n,h,d,j]=y
    output=[]
    for n in range(2,top+1):
        for d in range(3):
            s=[0]*(n+1)
            t=isqrt(powers[n,0,d,0])
            cost=[Q(0),Q(0)]
            weighted=[Q(0),Q(0)]
            for h in range(1,n+1):
                for j in range(1,h+1):
                    s[j]+=powers[n,h,d,j]
                p=[by[n,h,d,l] for l in range(h+1)]
                full=sum(x*3**(h-k) for k,x in enumerate(p))
                den=t*t*2**h
                excess=full-den
                assert excess==sum(s[j]*2**(h-j) for j in range(1,h+1))
                assert 2**h*p[0]==t*t+sum(s)
                assert sum(p[l]*(h-2*l)**2 for l in range(h+1))==h*t*t+2*s[2]
                vals=(p[0]-Q(t*t,2**h),Q(excess,3**h))
                for i,k in enumerate((2,3)):
                    assert Q(sum(s),k**h)<=vals[i]<=t*t
                    cost[i]+=vals[i]
                    weighted[i]+=vals[i]/(h*(h+1))
            for i in range(2):
                assert 0<=weighted[i]<=cost[i]<=n*(n+1)*weighted[i]
            expected=t*(3**n-2**n)
            output.append((n,d,t,full,excess,den,expected,*cost,*weighted))
    return output


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path)
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    assert not a.write or a.raw
    path=a.out/"parity_spectrum.csv"
    values=read(a.raw or path)
    top=values[-1][0]
    assert 2<=top<=32
    estimate(100 if a.extended else top)
    dist,summary=check(values,top,a.extended)
    weighted=products(values,dist,top)
    compare(path,HEAD,values,a.write)
    compare(a.out/"parity_products.csv",PRODUCTS,weighted,a.write)
    compare(a.out/"parity_distances.csv",DIST,dist,a.write)
    compare(a.out/"parity_scores.csv",STATS,summary,a.write)
    print("Verified",len(values),"mask groups and",len(dist),"pair bins through 2^"+str(top))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
