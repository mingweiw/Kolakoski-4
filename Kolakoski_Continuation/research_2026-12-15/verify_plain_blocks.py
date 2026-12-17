#!/usr/bin/env python3
"""Check two ordinary substring counts and the prefix endpoint calibration."""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter, defaultdict
from bisect import bisect_right
import csv

from verify_complexity import DATA, compare
from verify_single_count import generate, types

HEADER="N,h,n,sites,blocks,words,groups,pairs,distinct,site_histogram"
TESTS=("N,h,length,sites,drivers,local_length,blocks,"
       "global_pairs,global_peak,local_pairs,local_peak")


def size(h):
    return 2*3**h


def width(h):
    return 3**h>>h


def language(h):
    # Generate each tile literally. Equal words are compared byte by byte.
    owners=defaultdict(list)
    n=width(h)
    for v,(tile,guarded,_) in types(h).items():
        for i in range(len(tile)):
            z=guarded[i:i+n]
            assert len(z)==n
            owners[z].append(v)
    return len(owners),len({tuple(sorted(v)) for v in owners.values()})


def direct(n,h):
    m,d,width_h=size(n),size(h),width(h)
    w,_=generate(m+width_h)
    hist=Counter()
    for i in range(0,m,d):
        counts=Counter(w[j:j+width_h] for j in range(i,i+d))
        hist.update(counts.values())
    return [i*hist[i] for i in range(1,max(hist)+1)]


def endpoint(n):
    # Invert the prefix sums, once per height, using the same prefix array.
    m=size(n)
    _,s=generate(m+1)
    t=m
    for j in range(n):
        t=bisect_right(s,t)-1
    i=t
    for j in range(n):
        i=s[i]
    assert i<=m
    return t,m-i


def csvrows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def check(a):
    raw={int(r['N']):r for r in csvrows(DATA/'capped_words.csv')
         if int(r['scale'])==1 and int(r['N'])}
    g={int(r['N']):r for r in csvrows(DATA/'global.csv')}
    tab={}
    kinds={}
    total=0
    with a.path.open() as f:
        rows=csv.reader(f)
        assert next(rows)==HEADER.split(',')
        for row in rows:
            n,h,w,d,b,u,z,p,c=map(int,row[:-1])
            hist=list(map(int,row[-1].split()))
            assert 1<=h<=n<=3*h+2 and (n,h) not in tab
            assert (w,d,d//b)==(width(h),size(n),size(h))
            assert d==b*size(h) and hist[-1]>0
            assert sum(hist)==d and sum(i*v for i,v in enumerate(hist,1))==p
            assert all(v>=0 and v%i==0 for i,v in enumerate(hist,1))
            assert c==sum(v//i for i,v in enumerate(hist,1))<=b*u
            if h not in kinds:
                kinds[h]=language(h)
            assert kinds[h]==(u,z)
            if n==h:
                for k,t in zip(('classes','pairs','distinct','peak'),(u,p,c,len(hist))):
                    assert int(raw[h][k])==t
            if n<=(11 if a.extended else 8):
                assert hist==direct(n,h)
                total+=d
            tab[n,h]=(w,b,p,len(hist))
    last=max(n for n,h in tab)
    assert set(tab)=={(n,h) for h in range(1,last//3+1)
                       for n in range(h,min(last,3*h+2)+1)}
    result=[]
    for n in range(3,last+1):
        r=raw[n]
        assert int(r['n'])==width(n) and int(r['reach_C_sites'])==0
        assert int(r['sites'])==size(n)
        p,peak=map(int,(r['pairs'],r['peak']))
        t,tail=map(int,(g[n]['complete_driver'],g[n]['tail']))
        assert 0<=tail<2**n
        drivers=t+int(tail!=0)
        if n<=28:
            assert (size(n)+drivers-1)//drivers>=width(n)
        if n<=(11 if a.extended else 8):
            assert endpoint(n)==(t,tail)
            assert p==sum(i*v for i,v in enumerate(direct(n,n),1))
        h=n//3
        w,b,j,big=tab[n,h]
        result.append((n,h,width(n),size(n),drivers,w,b,p,peak,j,big))
    compare(a.summary,TESTS,result,a.write)
    print('Checked',len(tab),'block histograms,',len(result),'paired tests,',
          total,'local starts by raw byte comparison. Last test',result[-1])


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--path',type=Path,default=DATA/'plain_blocks.csv')
    parser.add_argument('--summary',type=Path,default=DATA/'plain_tests.csv')
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--extended',action='store_true')
    check(parser.parse_args())


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
