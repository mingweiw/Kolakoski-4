#!/usr/bin/env python3
"""Check extra strong generations, full smooth counts and endpoint correlations."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from pathlib import Path
from itertools import product

from verify_complexity import DATA, rows, compare, exact_cap
from verify_heights import levels, totals, COUNTS
from verify_coverage import realize, identify
from verify_single_count import types

TITLES="h,words,equal,different,excess,empty_excess,single_excess,positive_part"
COUNTER="n,smooth,right_special,strong"
RECT="h,words,excess,empty_excess,single_excess,absolute_sum,left_squares,right_squares"


def levels_check(data,last,write):
    # Count P(n) by accumulating the two differences and separately by
    # summing all hinges. A generation with no intersecting hinges costs
    # nothing in the second calculation.
    points={int(r['n']):tuple(map(int,r.values())) for r in rows(data/'complexity.csv')}
    old=max(points)
    last_row,=rows(data/f'strong{last}.csv')
    cap=exact_cap(data,int(last_row['minimum']))
    selected=set(points)|set(range(100000,cap+1,100000))|{cap}
    selected.update(2**i for i in range(1,cap.bit_length()) if 2**i<=cap)
    for j in range(31,last+1):
        record,=rows(data/f'strong{j}.csv')
        for key in ('minimum','maximum'):
            value=int(record[key])
            selected.update((value,value+1,value+2))
    assert max(selected)==cap and old<cap
    p={n:1+n for n in selected}
    from array import array
    all_bins=array('Q',[0])*(cap+1)
    previous=-1
    for (h,words,lo,hi,count,total,squares),hist in levels(data,'strong',last+1):
        assert h==previous+1 and words==2**h and total==4*(3**h-2**h)
        if h>0:
            assert lo>bound and lo>=min_width+2
        min_width,bound=lo,hi
        previous=h
        for m in range(lo,hi+1):
            if h>=2:
                assert hist[m]%4==0
            all_bins[m]+=hist[m]
        for n in selected:
            if n>hi:
                p[n]+=words*(n-1)-total
            elif n>lo:
                p[n]+=sum((n-1-m)*hist[m] for m in range(lo,n-1))
    assert previous==last+1
    value=right=1
    result=[]
    for n,c in enumerate(all_bins):
        if n in selected:
            assert value==p[n]
            row=(n,value,right,c)
            if n in points:
                assert points[n]==row
            if n>=old:
                result.append(row)
        value,right=value+right,right+c
    compare(data/'complexity_extra.csv',COUNTER,result,write)
    print('Verified all histograms through generation',last,'and',len(p),
          'hinge sums. Last row',result[-1])


def correlations(data,write):
    a=list(rows(data/'height_counts.csv'))
    more=data/'height_extra.csv'
    if more.exists():
        a.extend(rows(more))
    out=[]
    for h in range(1,len(a)-1):
        now,nxt=a[h:h+2]
        assert int(now['height'])==h and int(nxt['height'])==h+1
        x,y,z=(2*int(nxt[key])-9*int(now[key]) for key in ('words','empty','single'))
        n=int(now['words'])
        assert x==y+z and max(abs(x),abs(y),abs(z))<=n and (n+x)%4==0
        assert abs(y)<=int(now['empty']) and abs(z)<=int(now['single'])
        out.append((h,n,(n+x)//2,(n-x)//2,x,y,z,max(x,0)))
    compare(data/'endpoint_test.csv',TITLES,out,write)
    return out


def discrepancy(w):
    return w.count(2)-w.count(1)


def check_rectangles(h,literal):
    margins=[[Counter(),Counter()] for _ in range(2)]
    seen=set()
    size=energy=absolute=0
    signed=[0,0]
    for s,p in product(range(3),range(0,2**(h+1),2)):
        word,g=realize(h,p,s,True,True)
        least,b=realize(h,p,s,False,False)
        start=g-b
        end=start+len(least)
        assert 0<=start<end<=len(word) and word[start:end]==least
        left=word[:start+1]
        right=word[end-1:][::-1]
        tag=int(s!=0)
        margins[tag][0][left]+=1
        margins[tag][1][right]+=1
        a,b=discrepancy(left),discrepancy(right)
        mass=len(left)*len(right)
        size+=mass
        signed[tag]+=a*b
        absolute+=abs(a*b)
        energy+=a*a
        if h<=literal:
            tally=count=children=0
            for i,j in product(range(start+1),range(end,len(word)+1)):
                w=word[i:j]
                assert identify(w)==(h,p,s,g-i) and w not in seen
                seen.add(w)
                tally+=1 if w[0]==w[-1] else -1
                count+=1
                children+=2*w[0]*w[-1]
            assert (count,tally)==(mass,a*b)
            # Summing over complement pairs cancels the linear signs.
            assert children*2==9*mass+3*(a*len(right)+b*len(left))+a*b
    test=0
    for e in (0,1):
        shifted=types(h-1+e)
        expected=Counter(x[0] for x in shifted.values())
        assert expected==margins[e][0]==margins[e][1]
        sq=sum(delta*delta for w,g,delta in shifted.values())
        assert sq==sum(v*discrepancy(w)**2 for w,v in margins[e][1].items())
        after=types(h+e)
        assert 2*sum(len(w)**2 for w,_,_ in after.values())==(
            9*sum(len(w)**2 for w,_,_ in shifted.values())+sq)
        test+=sq
    assert abs(sum(signed))<=absolute<=energy==test
    return h,size,sum(signed),*signed,absolute,energy,test


def check(a):
    data=a.data
    levels_check(data,a.last,a.write)
    if a.height>31:
        t=totals(data,a.height)
        compare(data/'height_counts.csv',COUNTS,t[:32],False)
        compare(data/'height_extra.csv',COUNTS,t[32:],a.write)
        print('Extended height counts',t[-1])
    series=correlations(data,a.write)
    print('Endpoint counts',series[-1], 'correlation',float(Fraction(series[-1][4],series[-1][1])))
    rectangles=[]
    for h in range(1,13 if a.extended else 9):
        r=check_rectangles(h,6 if a.extended else 4)
        assert r[:5]==series[h-1][:2]+series[h-1][4:7]
        rectangles.append(r)
    if a.extended:
        compare(data/'endpoint_rectangles.csv',RECT,rectangles,a.write)
    else:
        saved=list(rows(data/'endpoint_rectangles.csv'))
        assert [tuple(map(int,r.values())) for r in saved[:8]]==rectangles
    print('Rectangle margins',sum(3*(2**r[0]) for r in rectangles),'last',rectangles[-1])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=DATA)
    p.add_argument('--last',type=int,default=31)
    p.add_argument('--height',type=int,default=31)
    p.add_argument('--write',action='store_true')
    p.add_argument('--extended',action='store_true')
    check(p.parse_args())
