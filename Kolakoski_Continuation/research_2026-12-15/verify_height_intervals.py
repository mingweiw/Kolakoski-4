#!/usr/bin/env python3
"""Check the maximal discrepancy transfer on finite ordinary trees."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product

from verify_complexity import DATA, rows, compare, extend
from verify_coverage import identify, realize

HEADER="h,words,bad_digits,bad_intervals,rect_bound,energy,length_squares"
THRESHOLD=8


def signed(w):
    return 2*w.count(2)-len(w)


def span(w):
    lo=hi=z=0
    for v in w:
        z+=2*v-3
        lo=min(z,lo)
        hi=max(z,hi)
    return hi-lo


def uniform(h):
    n=bad=wide=bound=0
    for s in range(3):
        for p in range(0,2**(h+1),2):
            w,c=realize(h,p,s,True,True)
            v,d=realize(h,p,s,False,False)
            diff=0
            for i in range(c-d+1):
                for j in range(c-d+len(v),len(w)+1):
                    z=w[i:j]
                    n+=1
                    a=(THRESHOLD*abs(signed(z))>len(z))
                    b=(THRESHOLD*span(z)>len(z))
                    assert a<=b
                    bad+=a
                    wide+=b
                    diff+=b
            cap=(THRESHOLD*span(w))**2
            assert diff<=cap
            bound+=cap
    return n,bad,wide,bound


def tiles(h,k,literal):
    n=mass=squares=energy=good=bad=retained=0
    large=Counter()
    second=[0]*(h+1)
    for key in product((1,2),repeat=h+1):
        word=bytes([key[0]])
        cuts=[list(range(2))]
        ancestors=[word]
        for c in key[1:]:
            starts=[0]
            for digit in word:
                starts.append(starts[-1]+digit)
            word=extend(word,c)
            ancestors.append(word)
            cuts=[[starts[j] for j in row] for row in cuts]+[list(range(len(word)+1))]
        n+=1
        length=len(word)
        mass+=length
        squares+=length**2
        energy+=signed(word)**2
        total=0
        for i in range(h+1):
            row=cuts[h-i]
            vals=[signed(word[a:b])**2 for a,b in zip(row,row[1:])]
            assert len(vals)==len(ancestors[h-i])
            second[i]+=sum(vals)
            total+=F(sum(vals))*F(6,5)**(h-i)
        # Cauchy with ratio 5/6, two maximal tiles per depth.
        assert span(word)**2<=12*total
        if not literal:
            continue
        # The proof uses 32. A threshold of 16 also suffices when
        # the retained interval covers at least three quarters.
        row=cuts[k]
        wide=max(b-a for a,b in zip(row,row[1:]))
        if wide*16>length:
            bad+=1
            continue
        good+=1
        edge=length//8
        for a,b in ((0,0),(edge,edge),(edge,0),(0,edge)):
            z=word[a:length-b]
            ht=identify(z)[0]
            assert h-k+1<=ht<=h
            assert abs(signed(z))>=abs(signed(word))-a-b
            large[z]+=1
            retained+=1
    assert n==2**(h+1) and mass==2*3**h
    assert max(large.values(),default=0)<=4*3**k
    return n,squares,energy,second,good,bad,retained


def run(a):
    stop=11 if a.extended else 9
    levels=[]
    extra=0
    previous=1
    summary=list(rows(DATA/'height_counts.csv'))
    out=[]
    for h in range(stop+1):
        k=min(h,8)
        n,squares,energy,second,good,bad,retained=tiles(h,k,h>=6)
        extra+=retained
        if h:
            assert 2*squares==9*previous+levels[-1]
        levels.append(energy)
        previous=squares
        assert all(v==3**(h-i)*levels[i] for i,v in enumerate(second))
        if 1<=h<=(6 if a.extended else 4):
            z=uniform(h)
            assert z[0]==int(summary[h]['words'])
            out.append((h,*z,energy,squares))
    assert extra
    path=DATA/'height_intervals.csv'
    if a.extended:
        compare(path,HEADER,out,a.write)
    else:
        assert [tuple(map(int,r.values())) for r in list(rows(path))[:4]]==out
    print('Height samples',sum(r[1] for r in out),'through',out[-1])
    print('Checked',2**(stop+2)-2,'ordinary types and',extra,'retained intervals')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--extended',action='store_true')
    p.add_argument('--write',action='store_true')
    run(p.parse_args())
