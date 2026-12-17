#!/usr/bin/env python3
"""Finite bounds on horizontal key densities and the mean path return time."""
import argparse
from fractions import Fraction as F
from math import ceil
import csv
import gzip
from collections import Counter
from itertools import groupby
from interval_bounds import bounds
from verify_complexity import DATA, rows, compare
from verify_packing import periodic_cutoff
from verify_periodic_paths import words
from verify_trit_pressure import forward

L=F(1499984389662743,10**15)
U=F(1500015600271525,10**15)
P=F(2058023,10**6)
S=10**16


def dual(t,B):
    # z[j] is an integer in units 1/S. Upper bounds for its convolution
    # with the positive-time return sequence have the same units.
    small=[]
    if t==1:
        # One fixed edge and no other return through time 59.
        start=60
        small=[(i,ceil(S/L**i)) for i in range(1,start)]
        a,b=1,B/4098
    else:
        start=30 if B<P else 18
        small=[(i,ceil(S/L**i)) for i in range(t,18,t)]
        for i in range(18,start):
            small.append((i,ceil(S*(2/L**i+P*(U/L)**i/769))))
        a,b=2,B/769
    r,g=ceil(S/L),ceil(S*U/L)
    A,G=ceil(S*a/L**start),ceil(S*b*(U/L)**start)
    x=y=0
    z=[]
    for j in range(100000):
        if j>=start:
            x=(r*x+A*z[j-start]+S-1)//S
            y=(g*y+G*z[j-start]+S-1)//S
        u=sum(c*z[j-i] for i,c in small if i<=j)
        nxt=S-x-y-(u+S-1)//S
        if nxt<=0:
            return z
        z.append(nxt)
    raise AssertionError("unexpected length")


def audit(t,B,z):
    # Re-evaluate every coefficient with finer upper rounding. Encode
    # two nonnegative polynomials as base-2^208 integers. A checked
    # bound on every coefficient rules out carries in the product.
    unit=10**36
    width=26
    r=g=unit
    major=[]
    for j in range(len(z)):
        if t==1:
            c=r+(ceil(g*B/4098) if j>=60 else 0)
        elif j<18:
            c=r if not j%t else 0
        else:
            c=2*r+ceil(g*(P if j<30 else B)/769)
        major.append(c)
        r=ceil(r/L)
        g=ceil(g*U/L)
    assert max(major)*sum(z)<1<<(8*width)
    def encode(x):
        return int.from_bytes(b"".join(v.to_bytes(width,"little") for v in x),"little")
    digits=(encode(major)*encode(z)).to_bytes(2*len(z)*width,"little")
    for i in range(0,len(z)*width,width):
        coef=int.from_bytes(digits[i:i+width],"little")
        assert 0<coef<=unit*S, (t,i//width,coef-unit*S)


def inputs():
    row,=(r for r in rows(DATA/"growth.csv") if int(r["h"])==33)
    assert int(row["lower_x1e15"])==L*10**15 and int(row["upper_x1e15"])==U*10**15
    assert int(row["prefactor_hi_x1e6"])==P*10**6
    assert periodic_cutoff()==18
    # The fixed left child first. Reversal gives the fixed right child.
    hit,=(r for r in rows(DATA/"initial_counts.csv") if
          (int(r["scan"]),int(r["n"]),int(r["h"]))==(31,59,37))
    assert int(hit["Bn"])==48142700661
    assert int(hit["lower"])==int(hit["upper"])==1
    lags={int(r["lag"]):int(r["max_h"]) for r in rows(DATA/"spacing_boxes.csv")}
    assert sorted(lags)==list(range(0,4097,2)) and max(lags.values())==36
    # Full tree checked by verify_triples.py --long. At each height
    # the outer lag is unchanged, even when a new bit is restored.
    with gzip.open(DATA/"triple1536_cases.csv.gz","rt") as f:
        d=[0]+[int(r["lag"]) for r in csv.DictReader(f)]
    assert len(d)==40481 and all(2<=v<=1536 and v%2==0 for v in d[1:])
    counts=Counter()
    first={}
    with gzip.open(DATA/"triple1536_lift.csv.gz","rt") as f:
        next(f)
        for r in csv.reader(f):
            i,j,p,c,g=map(int,r)
            assert 0<i<len(d) and 0<g<d[i] and c==1
            counts[j]+=1
            first[j]=min(first.get(j,d[i]),d[i])
    assert sorted(first)==list(range(24,36)) and counts[35]==8
    assert list(first[j] for j in sorted(first))==[292,346,346,346,462,740,740,790,874,966,1218,1462]
    print("First three-key spans through height 35",*[first[j] for j in sorted(first)])


TAG=bytes.maketrans(b"\x01\x02", b"\x03\x04")
FLIP=bytes.maketrans(b"\x01\x02", b"\x02\x01")

def length(t):
    # Required color at the marked position is given by the next trit.
    v=bytes([1+(t[0]!=0)])
    p=0
    for i in range(30):
        x=t[i%len(t)]
        assert v[p]==1+(x!=0)
        flip=(t[(i+1)%len(t)]!=0)^(p&1)
        p+=v.count(2,0,p)+(x==2)
        if i==29:
            n=len(v)+v.count(2)
            assert 0<=p<n
            return n
        b=bytearray(v)
        b[1::2]=b[1::2].translate(TAG)
        v=b.replace(b"\x02",b"\x01\x01").replace(b"\x04",b"\x02\x02").replace(b"\x03",b"\x02")
        if flip:
            v=v.translate(FLIP)


def small_periods(ext):
    result={}
    for m,g in groupby(words(6),lambda pair:len(pair[1])):
        vals=[]
        for _,t in g:
            n=length(t)
            if ext or not vals or len(vals)%73==0:
                assert n==forward((t*30)[:30])[1]
            vals.append((n,t))
        n,t=max(vals)
        j,size=(59,48142700661) if m==1 else (30,n)
        out,=bounds({j:{size:(1,size,size)}},True,j)
        assert out[0]==size and out[1]==61
        result[m]=(len(vals),n,"".join(map(str,t)),F(out[-1],10**6))
        print("Primitive period",m,"count",len(vals),"height-30 maximum",n,"prefactor",out[-1])
    return result


HEADER="period,paths,maximum30,trits,prefactor_x1e6,terms,mean_lower_x1e6"

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true",help="integrate every short path twice")
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    inputs()
    first=small_periods(args.extended)
    data=[]
    for t in range(1,19):
        count,n,trits,B=first.get(t,("","","",P))
        assert B<=P
        z=dual(t,B)
        audit(t,B,z)
        terms,value=len(z),sum(z)
        data.append((t,count,n,trits,int(B*10**6),terms,value*10**6//S))
        print("Period group",t,"terms",terms,"mean bound times one million",data[-1][-1])
    assert min(q[-1] for q in data)>362*10**6
    assert data[0][-1]>1669*10**6
    compare(DATA/"key_return_times.csv",HEADER,data,args.write)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    main()
