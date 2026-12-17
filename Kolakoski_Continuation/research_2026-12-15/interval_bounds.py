#!/usr/bin/env python3
"""Enclose the lengths of arbitrary smooth intervals at every integration height."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from growth import price, coefficients, roots
from verify_complexity import DATA, compare, rows
from verify_coverage import integers
from verify_squares import layers


INPUT = "h,n,words,phases,minimum,maximum,at_min,at_max"
HEAD = "n,anchor,minimum_anchor,maximum_anchor,lower_x1e6,upper_x1e6"


def input_rows(path,ext):
    src=defaultdict(dict)
    for h,n,w,p,x,y,a,b in integers(path,INPUT):
        assert h>=0 and n>=1 and 1<=x<=y and 0<a<=p*w and 0<b<=p*w
        assert p==1<<max(0,h-1) and n not in src[h]
        src[h][n]=(w,x,y,a,b)
    H=max(src)
    stop=max(src[0])
    assert list(src)==list(range(H+1))
    assert all(list(g)==list(range(1,stop+1)) for g in src.values())
    assert 12<=H<=28 and stop==55
    num=0
    for n,words in enumerate(layers(stop),1):
        for h in src:
            w,x,y,a,b=src[h][n]
            assert len(words)==w
            if h==0:
                assert (x,y,a,b)==(n,n,w,w)
            if n>=2:
                assert x>=src[h][n-1][1]+1 and y>=src[h][n-1][2]+1
            if h:
                assert x>=src[h-1][n][1] and y<=2*src[h-1][n][2]
        # Independent raw integrations, with both bottom colors.
        if n>12 and not ext:
            continue
        level=words
        extent = (6 if n<=12 else 3) if ext else 4
        for h in range(1,extent+1):
            z=[]
            for word in level:
                for c in (1,2):
                    y=bytearray()
                    for j,v in enumerate(word):
                        y.extend([c if j%2==0 else 3-c]*v)
                    z.append(bytes(y))
            level=z
            w,x,y,a,b=src[h][n]
            lengths=list(map(len,level))
            assert (min(lengths),max(lengths),lengths.count(x),lengths.count(y))==(x,y,2*a,2*b)
            num+=len(lengths)
    print("Checked",num,"literal images with both final colors.")
    return src


def bounds(src, arbitrary_start=False, first=0):
    """Use initial complete bounds from depth first, or start at a scalar envelope."""
    prior={int(r["h"]):r for r in rows(DATA/"slope_summary.csv")}
    stack,=(r for r in rows(DATA/"fixed_summary.csv")
            if r["mode"]=="stack_fixed" and int(r["h"])==33)
    h=int(stack["h"])
    beta,error=price(stack)
    l,u=roots(h,beta,int(stack["q"]))
    assert (l,u)==(F("1.499984389662743"),F("1.500015600271525"))
    def slope(depth):
        row=prior[depth]
        q=int(row["q"])
        return F(3*q-1,2*q),F(3*q+1,2*q),F(int(row["max_charge"]),2*q)
    H=max(src)
    anchor=28+h
    a,b,c=slope(28)
    def cert(z):
        d=coefficients(h,z)
        low=sum(x/(b if x>=0 else a)**k for k,x in enumerate(d))
        high=sum(x/(a if x>=0 else b)**k for k,x in enumerate(d))
        loss=c/(a-1)*sum(abs(x) for x in d)
        assert 0<low<=high
        return low,high,2*loss+error/(z-1)
    A,B,D=cert(l)
    C,E,G=cert(u)
    lo=[l**j for j in range(anchor+1)]
    hi=[u**j for j in range(anchor+1)]
    # Past 28 a scalar starting value must already describe a complete
    # image from height zero, so that the height-28 tile estimate applies.
    assert 0<=first<=H<=anchor and (H<=28 or first==H)
    for n in src[first]:
        low=[src[k][n][1] for k in range(first,H+1)]
        high=[src[k][n][2] for k in range(first,H+1)]
        for j in range(H,anchor):
            if arbitrary_start and j<28:
                # The image lies in a smooth row. Use the bound with
                # two partial tiles until the complete-tile depth is met.
                x,y,_=slope(28)
                z=F(int(prior[28]["interval_error_xq"]),2*int(prior[28]["q"]))
            else:
                x,y,z=slope(28 if j>=28 else 12)
            low.append(max(1,ceil(x*low[-1]-z)))
            high.append(floor(y*high[-1]+z))
        # Same two linear forms as growth.py applied to this input word.
        start=(A*low[-1]-D)/(B*lo[-1])
        end=(E*high[-1]+G)/(C*hi[-1])
        L=max(0,min([start]+[v/w for v,w in zip(low,lo[first:])]))
        U=max([end]+[v/w for v,w in zip(high,hi[first:])])
        assert 0<=L*lo[first]<=low[0]<=high[0]<=U*hi[first]
        if first==0:
            assert L<=n<=U
        yield n,anchor,low[-1],high[-1],floor(L*10**6),ceil(U*10**6)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    src=input_rows(a.data/"small_cuts.csv",a.extended)
    result=list(bounds(src))
    compare(a.data/"interval_bounds.csv",HEAD,result,a.write)
    for m in (3,6,9,12,15,20,28):
        x=min((r[-2]/10**6/r[0],r[0]) for r in result[m-1:2*m-1])
        y=max((r[-1]/10**6/r[0],r[0]) for r in result[m-1:2*m-1])
        print(f"Lengths at least {m}.  Lower {x[0]:.7f} ({x[1]})  Upper {y[0]:.7f} ({y[1]})")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
