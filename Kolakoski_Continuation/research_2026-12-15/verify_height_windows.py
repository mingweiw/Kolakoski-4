#!/usr/bin/env python3
"""Test transport between heights and the uniform slot identity using exact arithmetic."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import floor,ceil

from verify_coverage import realize
from verify_complexity import DATA, compare, rows, extend

Q=F(3,2)
TITLE="j,m,words_lower,words_upper,rectangles,pairs,interval_checks,slots"


def rectangle(h,p,s):
    v,c=realize(h,p,s,True,True)
    w,g=realize(h,p,s,False,False)
    a=c-g+1
    b=c-g+len(w)-1
    assert 1<=a<=b<len(v) and v[a-1:b+1]==w
    return v,c,a,b


def grow(j,p,s,start,colors):
    v,t,a,b=start
    bounds=list(range(len(v)+1))
    keys=[d-1 for d in v]
    # All coordinates here refer to the actual padded realization.
    for i,c in enumerate(colors,1):
        p|=((c-1)^(t&1))<<(j+i)
        cuts=[0]
        for d in v:
            cuts.append(cuts[-1]+d)
        for z,l in enumerate(bounds[:-1]):
            keys[z]|=((c-1)^(l&1))<<i
        a,b=cuts[a],cuts[b]+2
        bounds=[cuts[x]+1 for x in bounds]
        t=cuts[t]+1
        end=c if len(v)%2==0 else 3-c
        v=bytes([3-c])+extend(v,c)+bytes([end])
        assert rectangle(j+i,p,s)==(v,t,a,b)
    # Check individual ordinary images and their transported colors.
    slots=[]
    for i,key in enumerate(keys):
        w=bytes([1+(key&1)])
        for r in range(1,len(colors)+1):
            w=extend(w,1+((key>>r)&1))
        assert w==v[bounds[i]:bounds[i+1]]
        slots.append([(key,k) for k in range(len(w))])
    return len(v),a,b,bounds,slots


def overlap(a,b,c,d):
    return max(0,min(b,d)-max(a,c))


def test(j,m,stress):
    q=Q**m
    f,b,w=Counter(),Counter(),Counter()
    multiplicity=Counter()
    small=large=rectangles=pairs=tests=0
    for p,s in product(range(0,2**(j+1),2),range(3)):
        start=rectangle(j,p,s)
        v,_,a,beg=start
        L=len(v)
        small+=a*(L-beg)
        for i,k in product(range(a),range(beg,L)):
            multiplicity[k-i+1]+=1
        for colors in product((1,2),repeat=m):
            t,r,z,y,slots=grow(j,p,s,start,colors)
            large+=r*(t-z)
            rectangles+=1
            D=max([q]+[abs(x-q*i) for i,x in enumerate(y)]+
                  [abs(r-q*a),abs(z-q*beg),abs(t-q*L)])
            assert abs(r*(t-z)-q*q*a*(L-beg))<=4*D*(q*L+D)
            assert abs((y[a]-y[0])-r)<=3*D
            assert abs((y[L]-y[beg])-(t-z))<=4*D
            for i,k in product(range(a),range(beg,L)):
                length=k-i+1
                pairs+=1
                for slot in slots[i]:
                    f[length,slot]+=q
                for slot in slots[k]:
                    b[length,slot]+=q
                for row in slots[i:k+1]:
                    for slot in row:
                        w[length,slot]+=q/length
                if not stress:
                    continue
                # Every physical cell meeting the ideal coarse rectangle.
                for l in range(floor(i*q),ceil((i+1)*q)):
                    for right in range(floor(k*q),ceil((k+1)*q)):
                        tests+=1
                        aa,bb=y[i],y[k+1]
                        actual=right+1-l
                        normal=q*length
                        assert actual>0 and abs(l-aa)<=2*D and abs(right+1-bb)<=2*D
                        common=overlap(l,right+1,aa,bb)
                        # L1 between the actual and replacement densities.
                        err=1+(bb-aa)/normal-2*common/max(actual,normal)
                        assert err<=8*D/normal
    expect=q*q*2**m/(2*3**m)
    for counts in (f,b,w):
        assert len(counts)==2*3**m*len(multiplicity)
        assert all(c==expect*multiplicity[l] for (l,key),c in counts.items())
        assert set(counts)==set(f)
        by_length=Counter(l for l,key in counts)
        assert set(by_length)==set(multiplicity)
        assert set(by_length.values())=={2*3**m}
    assert small==int(list(rows(DATA/'height_counts.csv'))[j]['words'])
    assert large==int(list(rows(DATA/'height_counts.csv'))[j+m]['words'])
    return (j,m,small,large,rectangles,pairs,tests,2*3**m)


def main(a):
    out=[]
    for h in range(2,7 if a.extended else 5):
        for j in range(1,h):
            out.append(test(j,h-j,h<=4))
    path=DATA/'height_windows.csv'
    if a.extended:
        compare(path,TITLE,out,a.write)
    else:
        assert out==[tuple(map(int,r.values())) for r in list(rows(path))[:len(out)]]
    print('Checked',len(out),'height splits. Rectangles, pairs, interval tests and slots',
          *(sum(r[i] for r in out) for i in range(4,8)))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--extended',action='store_true')
    p.add_argument('--write',action='store_true')
    main(p.parse_args())
