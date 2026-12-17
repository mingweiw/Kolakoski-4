#!/usr/bin/env python3
"""How much of K or W supplements the periodic word at round 24?"""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import hashlib

from verify_complexity import DATA, compare, rows
from verify_coverage import realize, identify
from verify_circle30 import H, J, N, D, DIG, RANGES, chosen
from verify_index import PATH
from verify_index_images import IndexReader

TOP=19327348979
USER_MAX=667953
FIRST="key,ordinal"
HEAD="phase,seed,minimum,left,right,mask,key,ordinal,image,margin,W_start,K_start,sha256"
STEPS="first_length,last_length,W_start,K_start,phase,seed"


def firsts(path):
    info={}
    prior=-1
    with (gzip.open if path.suffix==".gz" else open)(path,"rt") as f:
        assert next(f).strip()==FIRST
        for line in f:
            k,t=map(int,line.split(","))
            assert prior<k<2<<H and 3<=t<=TOP
            info[k]=t
            prior=k
    assert set(info)=={k for _,_,k in chosen("tree_lost24.csv.gz","24,30,")}
    later={k for k,t in info.items() if t==TOP}
    assert len(later)==34
    for h,k,t,x,width in chosen("first_hits.csv.gz","30,"):
        if k in info:
            # Some short codes occur in both surveys.
            if k in later:
                assert t>TOP and x>D
                info[k]=t
                later.remove(k)
            else:
                assert info[k]==t
    assert not later and len(set(info.values()))==len(info)
    edges={int(r["key"]) for r in rows(DATA/"coverage_edges.csv")
           if int(r["N"])==32 and int(r["ordinal"])<3}
    assert len(edges)==3 and edges.isdisjoint(info)
    return info


def candidates(info):
    levels={int(r["height"]):r for r in rows(DATA/"height_counts.csv")}
    M=int(levels[H]["maximum"])
    assert USER_MAX+1==int(levels[H+1]["minimum"])
    # For displacement d, every expansion has length at least
    # 2+(d-2)*(4/3)^h. Thus two first images this far apart are
    # ordered even after subtracting the largest possible margin.
    sep=3+M*3**H//4**H
    assert 2*3**H+(sep-2)*4**H > M*3**H
    all_classes=[]
    early=0
    with gzip.open(DATA/"circle30_ranges.csv.gz","rt") as f:
        assert next(f).strip()==RANGES
        for r in f:
            p,s,mask,m,a,b=map(int,r.split(","))
            if not mask&1:continue
            ks=[p+s-1] if s else [p,p+1]
            t,k=min((info[k],k) for k in ks)
            assert (t>=TOP)==bool(mask&4)
            assert (t>=19159418768)==bool(mask&2)
            if m<=USER_MAX:
                all_classes.append((m,p,s,mask,a,b,k,t))
                early+=(m<464421)
    assert early==6364
    best=-1
    out=[]
    for m,p,s,mask,a,b,k,t in sorted(all_classes):
        if t+sep>best:
            out.append((p,s,m,a,b,mask,k,t))
        best=max(t,best)
    print("Full-length range ending at",USER_MAX,"eligible families",len(all_classes),
          "safe separation",sep,"candidates",len(out))
    return out


def checked(selected,binary,extended):
    saved={} if binary else {(int(r["phase"]),int(r["seed"])):r for r in
                             rows(DATA/"supplement_candidates.csv")}
    reader=IndexReader(binary,PATH,22) if binary else None
    out=[]
    try:
        for p,s,m,a,b,mask,k,t in selected:
            v,g=realize(H,p,s,False,False)
            assert len(v)==m and 0<=g<m
            word=v.translate(DIG)
            if reader:
                x,ph=reader.ask("image",t,H)
                assert ph==p and reader.ask("digits",t,1)==str(1+(k&1))
                if extended:
                    assert reader.ask("digits",x-g,len(v)).encode()==word
            else:
                x=int(saved[p,s]["image"])
            assert (x>=N)==bool(mask&2) and (x>=D)==bool(mask&4)
            start=x-g
            if extended:
                assert identify(v)==(H,p,s,g)
            out.append((p,s,m,a,b,mask,k,t,x,g,start,start+1,hashlib.sha256(word).hexdigest()))
    finally:
        if reader:reader.close()
    return out


def maxima(checked):
    out=[]
    for p,s,m,a,b,mask,k,t,x,g,u,v,sha in checked:
        if out and u<=out[-1][2]:continue
        if out and m==out[-1][0]:
            out.pop()
        if out:out[-1][1]=m-1
        out.append([m,USER_MAX,u,v,p,s])
    assert out[0][0]==445686 and out[-1][0]==538147
    assert all(a<=b and u+1==v for a,b,u,v,_,_ in out)
    tail=[list(map(int,r.values())) for r in rows(DATA/"circle30_steps.csv")]
    assert [r for r in out if r[0]>=464421]==tail
    # The first absent length in the union is exactly the first point
    # where the required supplement exceeds the common period length.
    joint=next(r for r in rows(DATA/"circle30_summary.csv") if r["absent"]=="joint")
    for off in (2,3):
        a,b,u=next((a,b,u[off-2]) for a,b,*u in out if b+u[off-2]>N)
        assert max(a,N-u+1)==int(joint["shortest"])
    return out


def main():
    p=ArgumentParser()
    p.add_argument("--first",type=Path,default=DATA/"supplement_first.csv.gz")
    p.add_argument("--binary",type=Path)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    if a.write and not a.binary:
        p.error("--write requires --binary")
    group=candidates(firsts(a.first))
    records=checked(group,a.binary,a.extended)
    result=maxima(records)
    compare(DATA/"supplement_candidates.csv",HEAD,records,a.write)
    compare(DATA/"supplement_steps.csv",STEPS,result,a.write)
    print("Steps",len(result))
    for row in result:print(*row)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O")
    main()
