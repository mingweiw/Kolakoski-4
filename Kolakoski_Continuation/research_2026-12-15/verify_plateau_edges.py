#!/usr/bin/env python3
"""Read every negative cycle directly without materializing the full graph."""
from argparse import ArgumentParser
from functools import lru_cache
from pathlib import Path

from circle_graph import middle, regimes
from verify_complexity import DATA, rows
from verify_coverage import tile


def certify(record):
    h,lo,hi,period,r,b,s,u,dim,swaps,saving,count=map(int,list(record.values())[:-1])
    assert (h,lo,hi)==list(regimes())[h-1]
    assert period==2*3**h and lo<r<=b<=s<=u<=hi and dim>=swaps
    cycle=list(map(int,record['witness'].split()))
    assert len(cycle)==len({x//4 for x in cycle})==count>0
    n=r-1

    @lru_cache(None)
    def read(v):
        assert 0<=v<2**h
        length,out=tile(h-1,v)
        stay=out|(v&1)
        return length,stay,stay^1

    @lru_cache(None)
    def protected(v):
        assert 0<=v<2**h
        return middle((v&1)+1,v//2,h-1)<=n

    total=0
    for a,z in zip(cycle,cycle[1:]+cycle[:1]):
        x,kind=divmod(a,4)
        y=z//4
        length,stay,change=read(x)
        if kind==0:
            assert change==y
            total+=length
        elif kind==1:
            total+=length
            if protected(stay):
                extra,_,end=read(stay)
                assert end==y
                total+=extra
            else:
                assert stay==y
        else:
            assert kind==2 and not protected(y)
            cost,_,end=read(y)
            assert end==x
            total-=cost
    assert total==-saving<0
    return h,n,count,saving,period-saving


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--path',type=Path,default=DATA/'cover_plateau.csv')
    parser.add_argument('--extra',type=Path,nargs='*',default=[])
    args=parser.parse_args()
    table={}
    for name in [args.path]+args.extra:
        for r in rows(name):
            h=int(r['h'])
            assert table.setdefault(h,r)==r
    tests=[certify(table[h]) for h in sorted(table)]
    print('Verified',len(tests),'cycles and',sum(t[2] for t in tests),'edges.')
    print('Last height, order, edges, saving and feasible cost',tests[-1])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
