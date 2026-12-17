#!/usr/bin/env python3
"""Check right extensions of short three-key matches and the span bound."""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as F
import gzip
from pathlib import Path

from growth import coefficients, price, roots
from triple_example import check_smooth
from verify_complexity import DATA, log_bounds, rows
from verify_key_times import TAG, FLIP
from verify_triples import EXP, HI, LO, Y


def stretch():
    # Complete images y_i of arbitrary driver intervals. At height 17
    # y_17 >= slope*d - offset by the positive charge search.
    row,=(r for r in rows(DATA/"image_charge.csv") if r["k"]=="17" and r["slope"]=="990")
    assert list(map(int,row.values()))==[17,11,990,65536,781031961,763891510,532729814330,1015]
    slope=F(990*3**17,1000*2**17)
    offset=F(532729814330,1000*2**17)
    r,=(z for z in rows(DATA/"slope_summary.csv") if z["h"]=="28")
    q,raw,full=(int(r[k]) for k in ["q","interval_error_xq","max_charge"])
    assert (q,raw,full)==(8192,25151710,10356958)
    a,b=F(3*q-1,2*q),F(3*q+1,2*q)
    assert 1<a<LO<HI<b
    for j in range(17,61):
        slope*=a
        offset=a*offset+F(raw if j<28 else full,2*q)
    s,=(r for r in rows(DATA/"fixed_summary.csv") if r["mode"]=="stack_fixed" and r["h"]=="33")
    beta,error=price(s)
    assert [LO,HI]==roots(33,beta,int(s["q"]))
    d=coefficients(33,LO)
    A=sum(x/(b if x>=0 else a)**k for k,x in enumerate(d))
    B=sum(x/(a if x>=0 else b)**k for k,x in enumerate(d))
    D=2*F(full,2*q)/(a-1)*sum(abs(x) for x in d)+error/(LO-1)
    assert 0<A<=B and D>0 and A*(1538*slope-offset)>D
    slope=A*slope/(B*LO**61*Y)
    offset=(A*offset+D)/(B*LO**61*Y)
    return slope,offset


def literal(word,phase):
    # Two adjacent marked cuts. Their entering colors agree if and
    # only if all lengths just before integration are even.
    w=word.translate(bytes.maketrans(b"12",b"\x01\x02"))
    for j in range(24):
        assert not len(w)%2
        if j==23:
            break
        v=bytearray(w)
        v[1::2]=v[1::2].translate(TAG)
        w=v.replace(b"\x02",b"\x01\x01").replace(b"\x04",b"\x02\x02").replace(b"\x03",b"\x02")
        if (phase>>j)&1:
            w=w.translate(FLIP)


def verify(data,extended):
    with gzip.open(DATA/"triple1536_cases.csv.gz","rt") as f:
        first=[None]+[(int(d),int(t),int(p),w.encode()) for d,x,p,c,t,m,w in list(csv.reader(f))[1:]]
    assert len(first)==40481
    by_lag=Counter(r[0] for r in first[1:])
    right=[]
    shapes=Counter()
    ids=set()
    for r in rows(data/"fourth.csv"):
        assert list(r)==["id","span","phase","word"]
        i,t,p,w=int(r["id"]),int(r["span"]),int(r["phase"]),r["word"].encode()
        d,f,q,v=first[i]
        assert 1<=i<len(first) and i not in ids and d<t<=3076 and p==q
        ids.add(i)
        assert w[:d+1]==v and len(w)==t+1 and w[0]==w[f]==w[d]==w[t]
        check_smooth(w)
        if extended:
            for a,b in ((0,f),(f,d),(d,t)):
                literal(w[a:b],p)
        right.append((d,t,w))
        shapes[f,d-f,t-d]+=1
    assert shapes=={(520,290,1784):2,(64,1216,1000):4}
    assert len(set(w for _,_,w in right))==2
    # A short pair of gaps, a middle pair and a short pair. If the
    # total is small the outward four-key words would meet at the
    # central letter. The reversed word overlaps it in one digit.
    joins=0
    for _,a,v in right:
        for _,b,w in right:
            if a+b>=3*1538 or v[-1]!=w[-1]:
                continue
            joins+=1
            try:
                check_smooth(v+w[-2::-1])
            except ValueError:
                continue
            raise AssertionError("possible join")
    assert joins==16
    audit=list(rows(data/"fourth_audit.csv"))
    assert len(audit)==len(by_lag)==498
    hits=Counter(d for d,_,_ in right)
    total=Counter()
    for d,r in zip(sorted(by_lag),audit):
        assert list(r)==["lag","cases","nodes","leaves","equal"]+[f"agree{j}" for j in range(1,25)]
        v,c,n,t,e,*match=map(int,r.values())
        assert v==d and c==by_lag[d] and n>=t>=c and e<=n
        assert sum(match)==e and match[-1]==hits[d] and all(x>=0 for x in match)
        total.update(cases=c,nodes=n,leaves=t,equal=e)
    assert total==dict(cases=40480,nodes=478415620,leaves=607162,equal=119663824)
    print("Extension totals",dict(total),"shapes",dict(shapes),"excluded joins",joins)


def numeric():
    pair=min(int(r['lag']) for r in rows(DATA/'returns.csv') if int(r['h'])==24 and int(r['cut_return']))
    assert pair==16
    lo,_=log_bounds(LO)
    _,hi=log_bounds(HI)
    assert EXP*lo>(EXP-1)*hi
    a,b=stretch()
    assert 1538*a>F("228.18665") and 16*a>F("2.37385") and b<F("1.08212")
    assert F("228.18665")+F("2.37385")-F("1.08212")==F("229.47838")
    z=(F("229.47838")/200)**EXP
    j=(z.numerator//z.denominator).bit_length()*30103//100000
    while z<10**j:
        j-=1
    assert j==1163 and 10**j<z<10**(j+1)
    print("Four-copy exclusion at 200 lengths through 10^"+str(j))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    p=ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--extended",action="store_true",help="integrate all three gaps in all six records")
    a=p.parse_args()
    verify(a.data,a.extended)
    numeric()
