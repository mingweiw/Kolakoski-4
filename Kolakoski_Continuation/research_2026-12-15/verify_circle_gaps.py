#!/usr/bin/env python3
"""The two height-28 omission sets at equal length, with guarded witnesses."""
from argparse import ArgumentParser
from gzip import open as gzopen
from pathlib import Path
from verify_complexity import DATA, rows, compare
from verify_coverage import identify, realize
from verify_long import Reader
from verify_index import PATH

J,H = 23,28
HEADER = ("absent,key,minimum,maximum,left,right,margin,count,ordinal,"
          "image,first_shortest,first_longest")
SCAN = "h,height,phase,seed,dummy"


def reference():
    n=next(int(r["length"]) for r in rows(DATA/"odd_circles.csv") if int(r["j"])==J)
    c=next(r for r in rows(DATA/"height_counts.csv") if int(r["height"])==H)
    lo,hi,all_words=(int(c[k]) for k in ("minimum","maximum","words"))
    assert 2*3**(H+2)<n
    edge={int(r["key"]) for r in rows(DATA/"coverage_edges.csv")
          if int(r["N"])==H+2 and int(r["ordinal"])<=2}
    assert len(edge)==3
    last=next(r for r in rows(DATA/"height_coverage.csv")
              if int(r["height"])==H-1 and r["word"]=="K")
    assert int(last["prefix"])<=n
    return n,lo,hi,all_words,edge


def absent(n,hi):
    # All missing keys at 2*3^(H+2) are among these records. The empty
    # terminal uses a union of the two singletons at that phase.
    late={}
    before=0
    checked=0
    with gzopen(DATA/"first_hits.csv.gz","rt") as f:
        assert next(f).strip()=="height,key,ordinal,position,width"
        for line in f:
            if line.startswith(str(H+1)+","):
                break
            if not line.startswith(str(H)+","):
                continue
            h,k,p,x,z=map(int,line.split(","))
            checked+=1
            assert x>before and h==H and p>=3 and z>0
            before=x
            if x+hi+1>n:
                # No first hit close enough for a partial rectangle.
                assert x-hi>=n and k not in late
                late[k]=(p,x)
    counts=next(r for r in rows(DATA/"appearance_summary.csv") if int(r["height"])==H)
    assert int(list(counts.values())[4])==checked and late
    return late


def read_lost(f):
    k=[]
    for r in rows(f):
        j,h,u=map(int,r.values())
        assert j==J and h==H and 0<=u<(2<<H)
        k.append(u)
    census=next(r for r in rows(DATA/"tree_incidence.csv")
                if int(r["j"])==J and int(r["h"])==H)
    assert len(k)==len(set(k))==int(census["keys"])-int(census["seen"])
    assert min(k)==int(census["min_key"])
    return sorted(k)


def read_scan(f,keys,reader):
    first={}
    for r in rows(f):
        t,p,y,b,u=map(int,r.values())
        if not t:
            assert b==2 and u==2**32-2
            continue
        assert 1<=t<=len(keys)
        k=keys[t-1]
        assert p>=3 and ((u&((2<<H)-2))|(b-1))==k
        if k in first:
            assert p>first[k][0]
            continue
        phase=0
        a=p
        for i in range(1,32):
            phase|=(1-a%2)<<i
            a=reader.query("sum",a)
            if i==H:
                first[k]=(p,a)
        assert phase==u and a==y
        assert int(reader.query("digits",p,1))==b
        print(f"Recovered first interior key {k} at driver {p}.",flush=True)
    assert sorted(first)==keys
    return first


def calculate(circle,late,reader,extended):
    n,lo,hi,all_words,edge=reference()
    assert not (set(circle)&set(late) or (set(circle)|set(late))&edge)
    total=0
    for name,absences in (("circle",circle),("K",late)):
        lost=0
        assert all(k^1 not in absences for k in absences)
        for k,(p,z) in sorted(absences.items()):
            seed=1+(k&1)
            phase=k&~1
            w,g=realize(H,phase,seed,False,False)
            v,t=realize(H,phase,seed,True,True)
            m,M=len(w),len(v)
            a=t-g
            b=M-m-a
            assert lo<=m<=M<=hi and a>=0 and b>=0 and v[a:a+m]==w
            if extended:
                assert identify(w)==(H,phase,seed,g)
                assert identify(v)==(H,phase,seed,t)
            size=(a+1)*(b+1)
            lost+=size
            short=z+1-g
            long=z+1-t
            if name=="circle":
                assert long>0 and long+M<=n
            else:
                assert long>=n
            if reader:
                assert reader.query("digits",long-1,M)=="".join(map(str,v))
            yield name,k,m,M,a,b,g,size,p,z,short,long
        print(f"{name} omits {len(absences)} keys and {lost:,} words.")
        total+=lost
    print(f"{all_words-total:,} words in both, {total:,} in exactly one.")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--lost",type=Path,default=DATA/"tree_lost23.csv")
    p.add_argument("--scan",type=Path)
    p.add_argument("--targets",type=Path)
    p.add_argument("--binary",type=Path)
    p.add_argument("--depth",type=int,default=21)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    keys=read_lost(args.lost)
    if args.targets:
        compare(args.targets,SCAN,[(H,H,k&~1,1+(k&1),0) for k in keys],True)
        return
    assert not args.write or (args.binary and args.scan)
    reader=Reader(args.binary,PATH,args.depth) if args.binary else None
    path=DATA/"circle_gaps.csv"
    n,lo,hi,all_words,edge=reference()
    try:
        if args.scan:
            assert reader
            early=read_scan(args.scan,keys,reader)
        else:
            early={int(r["key"]):(int(r["ordinal"]),int(r["image"]))
                   for r in rows(path) if r["absent"]=="circle"}
        assert sorted(early)==keys
        result=list(calculate(early,absent(n,hi),reader,args.extended))
        compare(path,HEADER,result,args.write)
    finally:
        if reader:
            reader.close()


if __name__=="__main__":
    main()
