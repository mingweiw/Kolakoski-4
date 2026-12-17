#!/usr/bin/env python3
"""Check actual three-copy witnesses in W and K, including their ancestor keys."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

from long_index import check
from triple_keys import HEAD, assemble
from verify_complexity import DATA, compare, rows
from verify_index_images import IndexReader

RESULT="length,span,second_offset,start_W,start_K,target,ancestor,flip,sha256"
LONG=DATA/"word_index_long.bin"


def locate(key,t,r,top):
    # Two overlapping lists of parities suffice. At h>31 first compute
    # S^(h-31)(t), then ask the directory for 31 more iterations.
    n,h,phi,seed,left,span,g1,g2,i,j,code,margin,two=key
    assert 31<h<=62 and span==g1+g2 and 0<g1<span
    u,b=r.ask("image",t,h-31)
    if u>top:
        return None
    y,c=r.ask("image",u,31)
    actual=b|(c<<(h-31))
    if y<left or (actual^phi)%(1<<h):
        return False
    if seed and int(r.ask("digits",t,1))!=seed:
        return False
    return y-left,int(actual!=phi)


def search(src,keys,r,top,cap):
    answers={}
    unknown=set()
    count=0
    for row in rows(src):
        assert list(row)==["target","ordinal","image","digit","phase"]
        i,t,x,d,p=map(int,row.values())
        if not i:
            continue
        n,h,phi,seed,_,span,gap,*_=keys[i-1]
        assert p==phi%(1<<32) and seed in (d,0)
        if n in answers or (1-x%2)!=((phi>>32)&1):
            continue
        result=locate(keys[i-1],t,r,top)
        count+=1
        if result is None:
            unknown.add(n)
        if not result:
            continue
        start,flip=result
        if start+span+n>cap:
            unknown.add(n)
            continue
        w=r.ask("digits",start,n)
        assert w==r.ask("digits",start+gap,n)==r.ask("digits",start+span,n)
        answers[n]=(n,span,gap,start,start+1,i,t,flip,sha256(w.encode("ascii")).hexdigest())
        print("Matched",n,"digits at W",start,"offsets",gap,span,flush=True)
    print("Inspected",count,"candidates. Unresolved beyond directory",sorted(unknown-set(answers)))
    return sorted(answers.values())


def verify(keys,saved,index,top,cap):
    table={(int(q["to_n"]),int(q["span"])) for q in rows(DATA/"triple_records.csv")}
    seen=set()
    for z in saved:
        n,span,gap,start,k,i,t,flip=map(int,z[:-1])
        assert n not in seen and (n,span) in table
        seen.add(n)
        assert k==start+1 and start>=0 and t>0 and flip in (0,1)
        key=keys[i-1]
        assert key[0]==n and (span,gap)==key[5:7]
        assert len(z[-1])==64 and int(z[-1],16).bit_length()<=256
        if index:
            assert start+span+n<=cap
            assert locate(key,t,index,top)==(start,flip)
            w=index.ask("digits",start,n)
            assert w==index.ask("digits",start+gap,n)==index.ask("digits",start+span,n)
            assert sha256(w.encode("ascii")).hexdigest()==z[-1]
        print(n,"at W",start,"K",k,"offsets",gap,span)
    assert {105228,105542,105546}<=seen
    print("Checked",len(seen),"witnesses",("directly" if index else "against the smooth-word records"))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path,help="word_index executable for checking the digits")
    p.add_argument("--index",type=Path,default=LONG)
    p.add_argument("--depth",type=int,default=22)
    p.add_argument("--keys",type=Path,default=DATA/"triple_keys.csv")
    p.add_argument("--raw",type=Path,help="candidate matches of the first 31 colors from span_scan")
    p.add_argument("--write",action="store_true")
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--extended",action="store_true",help="recompute the keys by literal integration")
    a=p.parse_args()
    assert not a.raw or a.binary
    assert not a.write or a.raw
    keys=[tuple(map(int,r.values())) for r in rows(a.keys)]
    compare(a.keys,HEAD,keys,False)
    if a.extended:
        assert keys==assemble()
    if a.write:
        compare(a.out/"triple_keys.csv",HEAD,keys,True)
    dest=a.out/"triple_hits.csv"
    index=None
    top=cap=0
    if a.binary:
        top,cap=check(a.index,False)
        index=IndexReader(a.binary,a.index,a.depth)
    try:
        if a.raw:
            results=search(a.raw,keys,index,top,cap)
            compare(dest,RESULT,results,a.write)
        saved=[list(q.values()) for q in rows(dest)]
        compare(dest,RESULT,saved,False)
        verify(keys,saved,index,top,cap)
    finally:
        if index:
            index.close()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
