#!/usr/bin/env python3
"""Identify the parity lists attaining the histogram endpoints and check visits."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import csv
import gzip
from pathlib import Path
from verify_complexity import DATA,compare
from verify_forecast import HFILE,items
from verify_observations import word_and_integral
from verify_index import PATH
from verify_index_images import IndexReader

HEADER="N,height,parity,position,digit"
SUMMARY="N,height,parity,count,ones,twos,first,last,min_gap,max_gap"
TARGET="N,height,parity,position,digit,previous_gap"
TASKS=[(17,9,11),(32,22,24)]


def read(src):
    with src.open() as f:
        g=csv.reader(f)
        assert next(g)==HEADER.split(",")
        for r in g:
            yield tuple(map(int,r))


def literal():
    # Keep the words small enough to compute the entire image by run sums.
    k,low,high=TASKS[0]
    end=1<<k
    for _ in range(high):
        end=(5*end+2)//3
    w,s=word_and_integral(end+128)
    freq=Counter()
    keys=[]
    for i in range(1<<k):
        x=i
        a=0
        for j in range(high):
            a|=(x&1)<<j
            x=s[x]
        keys.append(a)
        for h in range(low,high+1):
            z=a%2**h
            freq[h,z,0]+=1
            freq[h,z,w[i]]+=1
    out=[]
    for h in range(low,high+1):
        ext=set()
        for d in (0,1,2):
            counts=[freq[h,z,d] for z in range(2**h)]
            a,b=min(counts),max(counts)
            ext.update(z for z,c in enumerate(counts) if c==a or c==b)
        for i,a in enumerate(keys):
            z=a%2**h
            if z in ext:
                out.append((k,h,z,i,w[i]))
    return sorted(out,key=lambda r:(r[1],-r[2],r[3]))


def inspect(visits,tasks=TASKS):
    records=defaultdict(list)
    for n,h,f,i,d in visits:
        assert 0<=i<2**n and 0<=f<2**h and d in (1,2) and i%2==f%2
        row=records[n,h,f]
        assert not row or row[-1][0]<i
        row.append((i,d))
    hs={(n,j) for n,l,h in tasks for j in range(l,h+1)}
    assert {(n,j) for n,j,f in records}==hs
    bins=defaultdict(Counter)
    with gzip.open(DATA/HFILE,"rt") as f:
        for n,h,t,a,b,c,*_ in items(f):
            if (n,h) in hs:
                for j,z in enumerate([c,a,b]):
                    if z:
                        bins[n,h,j][t]=z
    picked=set()
    for n,h in sorted(hs):
        for d in range(3):
            c=bins[n,h,d]
            assert sum(c.values())==2**h
            for v in {min(c),max(c)}:
                matches=[k for k,row in records.items() if k[:2]==(n,h)
                    and sum(d==0 or d==a for _,a in row)==v]
                assert len(matches)==c[v], (n,h,d,v,len(matches),c[v])
                picked.update(matches)
    assert picked==set(records)
    n=tasks[-1][0]
    h=n-9
    lo,hi,label={32:(391,643,1602864),33:(390,644,6744462)}[n]
    counts=bins[n,h,0]
    assert min(counts)==lo and max(counts)==hi
    assert sum(v for t,v in counts.items() if t>640)==1
    f,=(k[2] for k,v in records.items() if k[:2]==(n,h) and len(v)==hi)
    assert f==label
    print("Only list beyond 640 at height",h,":",f,format(f,f"0{h}b")[::-1],flush=True)
    return records,(n,h,f)


def summary(records):
    for k,row in sorted(records.items()):
        a=sum(x==1 for _,x in row)
        gaps=[j-i for (i,_),(j,_) in zip(row,row[1:])]
        assert gaps and min(gaps)>0
        yield (*k,len(row),a,len(row)-a,row[0][0],row[-1][0],min(gaps),max(gaps))


def check_index(records,target,program,depth,others,sums):
    w=IndexReader(program,PATH,depth)
    ntests=0
    for k in [target]+([k for k in records if k!=target] if others else []):
        n,h,f=k
        if n<32:
            continue
        for i,d in records[k]:
            value,phase=w.ask("image",i,h)
            assert phase==(2**h-1-f)*2
            assert w.ask("digits",i,1)==str(d)
            if sums and k==target:
                j=i
                for t in range(h):
                    assert (j&1)==((f>>t)&1)
                    j=w.ask("sum",j)
                assert j==value
            ntests+=1
            if ntests%256==0:
                print("Indexed",ntests,w.count,"queries",flush=True)
        print("Confirmed",k,"from",len(records[k]),"visits.",flush=True)
    w.close()
    print("All checked images, digits and requested sums agree.")


def verify(rows,new,a):
    tasks=[(33,23,25)] if new else TASKS
    suffix="33" if new else ""
    records,top=inspect(rows,tasks)
    if new:
        halves=Counter((i>>32,d) for i,d in records[top])
        assert halves=={(0,1):145,(0,2):166,(1,1):173,(1,2):160}
        assert top[2]%(1<<23)!=1602864
    result=list(summary(records))
    peak=next(r for r in result if r[:3]==top)
    print("Peak",peak,flush=True)
    z=records[top]
    subset=[(*top,i,d,i-z[r-1][0] if r else 0) for r,(i,d) in enumerate(z)]
    compare(a.out/("parity_extrema"+suffix+".csv"),HEADER,rows,a.write)
    compare(a.out/("parity_summary"+suffix+".csv"),SUMMARY,result,a.write)
    compare(a.out/f"parity_{len(z)}.csv",TARGET,subset,a.write)
    print("Checked",len(rows),"site records in",len(records),"lists.",flush=True)
    if a.index:
        check_index(records,top,a.index,a.depth,a.all,a.sums)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,nargs=2,metavar=("TINY","FULL"))
    p.add_argument("--next",type=Path,help="raw data from the scan of 2^33 positions")
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--index",type=Path)
    p.add_argument("--depth",type=int,default=22)
    p.add_argument("--all",action="store_true",help="check all listed visits over the larger prefix")
    p.add_argument("--sums",action="store_true",help="also follow each peak visit one sum at a time")
    a=p.parse_args()
    assert not a.write or a.raw or a.next
    assert a.index or not (a.all or a.sums)
    if a.raw or not a.next:
        paths=a.raw or [a.out/"parity_extrema.csv"]
        rows=[z for f in paths for z in read(f)]
        if a.extended:
            assert [r for r in rows if r[0]==17]==literal()
            print("All small endpoint visits agree with direct run sums.",flush=True)
        verify(rows,False,a)
    if a.next or not a.raw:
        verify(list(read(a.next or a.out/"parity_extrema33.csv")),True,a)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
