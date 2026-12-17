#!/usr/bin/env python3
"""Finite parent, address and overlap tests for Dirichlet sampling."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product,groupby
from verify_complexity import DATA,rows,extend,log_bounds,compare

q=F(3,2)


def constants(write):
    r=F(1,84000)
    y=r*r
    s=F(171,100)
    assert y*(5-y)/(2*(1-y)**3)<F(4,10**10)
    loq,hiq=log_bounds(q)
    lo2,hi2=log_bounds(F(2))
    B=s*(s+1)*y/2+y*y*(5-3*y)/(1-y)**2
    assert lo2/hiq>F(17,10) and s*loq-hi2>B
    row,=(r for r in rows(DATA/"complexity_bounds.csv") if r["h"]=="35" and r["q"]=="28000")
    assert F(int(row["d_upper_x1e15"]),10**15)<s
    data=[(10,36,113),(1000,48,130),(10**6,66,150),(10**12,100,184),(10**100,602,446)]
    for k,h,m in data:
        rem=F(m,10**6)-(k-1)/q**h
        assert rem>0 and rem**2>h*B
        print("k",k,"height",h,"upper bound",m,"per million")
    compare(DATA/"dirichlet_bounds.csv","length,height,tv_upper_x1e6",data,write)


def parent(depth):
    layer=[b""]
    weight=lambda w:F(1,(len(w)+4)**2)
    # Integer order s=2. The leaf layer must not send any mass.
    a=b=c=d=F(0)
    for j in range(depth+1):
        assert len(set(layer))==2**j
        nxt=[]
        for w in layer:
            z=len(w)+4
            f=weight(w)
            t=len(list(groupby(w)))
            a+=f
            b+=f*F(t+2,z)
            if j==depth:continue
            g=F(6+sum(w),z)
            assert g==q+F(w.count(2)-w.count(1),2*z)
            c+=2*f*g**-2
            d+=2*f*g**-3
            for h in (1,2):
                v=extend(w,h,True)
                assert len(v)+4==g*z and len(list(groupby(v)))==len(w)+2
                nxt.append(v)
        layer=nxt
    assert a==c+F(1,16) and b==d+F(1,32)
    print("Both finite identities checked on",2**(depth+1)-1,"strong words")


def addresses(depth,h):
    layer=[b""]
    base=[]
    for _ in range(depth+1):
        base.extend(layer)
        layer=[extend(w,c,True) for w in layer for c in (1,2)]
    Z=sum(F(1,(len(v)+4)**2) for v in base)
    ratio=(2/q**2)**h
    seen=set()
    totals=Counter()
    total=loss=F(0)
    z=q**h
    for v in base:
        B=len(v)+4
        pv=F(1,B**2)/Z
        R=pv/2**h
        loss+=pv*4/B
        for path in product((1,2),repeat=h):
            w=v
            pts=[(i,i+1,0) for i in range(len(v))]
            for j,c in enumerate(path):
                sums=[1]
                for digit in w:sums.append(sums[-1]+digit)
                pts=[(sums[i],sums[t],l+(((c-1)^(i&1))<<j)) for i,t,l in pts]
                w=extend(w,c,True)
            assert w not in seen
            seen.add(w)
            A=len(w)+4
            Q=R*A/(B*z)
            P=F(1,A**2)/Z
            # Cube the overlap identity at alpha=1/3.
            assert P*Q**2==ratio*R**3
            total+=Q
            for digit,(i,t,code) in zip(v,pts):
                raw=bytes([digit])
                for j in range(h):raw=extend(raw,1+((code>>j)&1))
                assert raw==w[i:t]
                for o in range(t-i):totals[digit,code,o]+=Q/A
    assert total==1 and len(totals)==2*3**h
    assert set(totals.values())=={(1-loss)/(2*3**h)}
    print("Lift",h,"paths",len(seen),"full address count",len(totals))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    constants(a.write)
    parent(12 if a.extended else 8)
    for h in range(1,7 if a.extended else 5):addresses(4 if a.extended else 3,h)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Keep assertions enabled")
    main()
