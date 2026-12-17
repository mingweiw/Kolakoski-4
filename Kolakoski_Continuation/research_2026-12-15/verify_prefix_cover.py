#!/usr/bin/env python3
"""Integer proof of the finite multiplicative covers in prefix_scales.md."""
from fractions import Fraction as F
from math import ceil, floor
from verify_thirds import length_constants

Q=F(3,2)
LO=F('1.499984389662743')
HI=F('1.500015600271525')
A=F('.9999')
B=F('1.0001')
GRID=10**14


def scales(j,short,balanced):
    k=abs(j)
    if short:
        a,b=Q-F(1,56000),Q+F(1,56000)
        low,high=(a/Q)**k,(b/Q)**k
    else:
        low,high=A*(LO/Q)**k,B*(HI/Q)**k
        if not k:
            low=high=F(1)
    if j<0:
        low,high=1/high,1/low
    if balanced:
        high=F(1)
    return low,high


def certificate(short,balanced,C,R=400):
    # Prove that for any positive u there are j, m with |j|<=R
    # and b_j*u < 3^m/q^j < C*a_j*u. Only 1<=u<=3 is needed.
    # Work inward at the endpoints. Require strict overlap.
    records=[]
    for j in range(-R,R+1):
        a,b=scales(j,short,balanced)
        if C*a<=b:
            continue
        m=0
        x=Q**(-j)
        while x<b:
            x*=3
            m+=1
        while x>=3*b:
            x/=3
            m-=1
        assert b<=x<3*b
        for r in (0,1):
            lo=ceil(GRID*x/(C*a))
            hi=floor(GRID*x/b)
            if hi>lo:
                records.append((lo,hi,j,m+r))
            x*=3
    records.sort()
    i=0
    edge=GRID
    chosen=[]
    while edge<=3*GRID:
        z=(edge,0,0,0)
        while i<len(records) and records[i][0]<edge:
            l,h,j,k=records[i]
            z=max(z,(h,edge-l,j,k))
            i+=1
        assert z[0]>edge, (C,edge)
        edge=z[0]
        chosen.append(z)
    assert min(t[1] for t in chosen)>0
    print("One step" if short else "Long images",
          "balanced" if balanced else "unrestricted",
          "factor",C,"intervals",len(chosen),
          "max |j|",max(abs(t[2]) for t in chosen),
          "min overlap in grid units",min(t[1] for t in chosen))


def main():
    length_constants()
    for short,balanced,price in ((True,False,'1.00788'),(True,True,'1.00496'),
                                  (False,False,'1.00723'),(False,True,'1.00463')):
        certificate(short,balanced,F(price))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
