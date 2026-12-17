#!/usr/bin/env python3
"""Compare the round-24 circle with a prefix of length twice 3^33."""
import gzip
import hashlib
from collections import Counter
from pathlib import Path
from argparse import ArgumentParser

from verify_complexity import DATA, compare, rows
from verify_circle30 import DIG, chosen
from verify_minima31 import LAST, THRESH, short
from verify_index_images import IndexReader
from verify_index import PATH
from verify_coverage import identify, realize

H,J,D=31,24,2*3**33
N0,N1=667954,1001871
TOP=38654705578
HEADER="height,key,count,first"
SUMMARY=("prefix,requested,circle_zeros,empty_families,single_families,empty,"
         "single,words,total_length,shortest,phase,seed,ties,longest")
CLASSES="phase,seed,minimum,left,right,words,margin,key,ordinal,position,first_W,first_K"
FULL="prefix_W,prefix_K,phase,seed,minimum,left,right,margin,ordinal,position"
STEPS="first_length,last_length,W_start,K_start,phase,seed"


def options(p,s):
    return (p+s-1,) if s else (p,p+1)


def cuts():
    z={int(v["j"]):v for v in rows(DATA/"odd_circles.csv")}
    d=2*int(z[J-16]["sum"])*(1<<15)
    assert int(z[J-15]["length"])*(1<<15)==next(int(v["cuts"]) for v in
               rows(DATA/"tree_incidence.csv") if v["j"]=="24" and v["h"]=="30")
    return d


def bounds():
    z={int(v["j"]):v for v in rows(DATA/"strong_levels.csv")}
    assert 2+int(z[H-2]["minimum"])==N0 and 1+int(z[H-1]["minimum"])==N1
    assert int(next(v for v in rows(DATA/"height_counts.csv") if v["height"]=="31")["words"])==473021714048192374456
    pre=[row for row in rows(DATA/"height_coverage.csv") if row["height"]=="30"]
    assert len(pre)==2 and max(int(r["prefix"]) for r in pre)<D
    edge={int(r["ordinal"]):int(r["key"]) for r in rows(DATA/"coverage_edges.csv") if r["N"]=="33"}
    assert min(t for t in edge if t>=3)==TOP
    return set(edge.values())


def zeros(raw,need):
    if need:
        stream=need.open()
        assert next(stream).strip()=="height,key"
    M=cuts()
    total=0
    out=set()
    prev=-1
    visits=Counter()
    with (gzip.open if raw.suffix==".gz" else open)(raw,"rt") as f:
        assert next(f).strip()==HEADER
        for line in f:
            h,k,c,t=map(int,line.split(","))
            assert h==H and prev<k<1<<32 and 0<=c<=M
            prev=k
            if need:assert next(stream)==f"{h},{k}\n"
            if not c:
                assert t==-1
                out.add(k)
            else:assert 0<=t<M
            visits[c]+=1
            total+=1
    if need:
        assert stream.read()==""
        stream.close()
    print("Driver length",M,"targets",total,"count bins",sorted(visits.items()))
    return total,out


def omitted(absent):
    gaps={}
    early=[]
    old=0
    count=0
    edges=bounds()
    for h,p,s,m,a,b,g,w in chosen("appearance_codes.csv.gz","31,"):
        assert N0<=m<=m+a+b<=1694147 and 0<=g<m
        ks=options(p,s)
        if m>=THRESH:count+=1
        if absent.issuperset(ks):
            assert edges.isdisjoint(ks)
            if m<THRESH:
                early.append((p,s,m,g))
            else:
                gaps[p,s]=m,a,b,g
    assert count==530743 and gaps
    for _,h,p,s,m,a,b in chosen("missing.csv.gz","33,"):
        ks=options(p,s)
        if absent.issuperset(ks):
            old+=1
            assert gaps[p,s][:3]==(m,a,b)
    assert len(gaps)==old
    first=min(r[0] for r in gaps.values())
    print("First gap",first,"shared classes",len(gaps),"circle omissions in initial 7552",len(early))
    return gaps,first,set(early)


def scores(total,absent,gaps):
    ks={k for p,s in gaps for k in options(p,s)}
    freq={}
    for _,k,t,x,w in chosen("first_hits.csv.gz","31,"):
        if k in ks:
            assert k not in freq and t>=TOP and x>=D
            freq[k]=t,x
    assert freq.keys()==ks
    samples=[]
    for (p,s),(m,a,b,g) in gaps.items():
        t,x,k=min((*freq[k],k) for k in options(p,s))
        samples.append((p,s,m,a,b,(a+1)*(b+1),g,k,t,x,x-g,x-g+1))
    samples.sort(key=lambda row:(row[2],row[0],row[1]))
    p,s,m=samples[0][:3]
    q0=sum(1 for r in samples if not r[1])
    y0=sum(r[5] for r in samples if not r[1])
    y=sum(r[5] for r in samples)
    mass=sum(r[5]*(2*r[2]+r[3]+r[4])//2 for r in samples)
    longest=max(r[2]+r[3]+r[4] for r in samples)
    ties=sum(r[2]==m for r in samples)
    summary=(D,total,len(absent),q0,len(samples)-q0,y0,y-y0,y,mass,m,p,s,ties,longest)
    last=max(samples,key=lambda r:r[10]+r[2]+r[4])
    p,s,m,a,b,_,g,k,t,x,u,v=last
    full=(u+m+b,v+m+b,p,s,m,a,b,g,t,x)
    print("Overall",summary)
    print("Last rectangle",full)
    return samples,summary,full


def late(samples):
    update=[]
    for p,s,m,a,b,area,g,k,t,x,u,v in samples:
        if m>N1:break
        if update and u<=update[-1][2]:continue
        if update and update[-1][0]==m:update.pop()
        if update:update[-1][1]=m-1
        update.append([m,N1,u,v,p,s])
    assert all(b>=a and u>=D and v==u+1 for a,b,u,v,p,s in update)
    print("Late steps",len(update),*update[:4],"...",update[-1])
    return update


def earlier(absent,first,early,source):
    assert first<=LAST+1
    out=[]
    edges=bounds()
    for p,s,m,g in short(source):
        ks=options(p,s)
        if m<first and absent.issuperset(ks):
            assert edges.isdisjoint(ks)
            out.append((p,s,m,g))
            if m<THRESH:early.remove((p,s,m,g))
    assert not early
    print("Additional short classes",len(out))
    return out


def request(early,dest):
    keys=sorted({k for p,s,m,g in early for k in options(p,s)})
    print("Short requests",len(keys))
    with dest.open("w") as f:
        f.write("j,height,key\n")
        for k in keys:f.write(f"{J},{H},{k}\n")

def check_hits(samples,steps,full,binary,write):
    targets={(p,s) for *_,p,s in steps}
    targets.add(tuple(full[2:4]))
    reader=IndexReader(binary,PATH,22) if binary else None
    try:
        for i,row in enumerate(samples):
            p,s,m,a,b,area,g,k,t,x,u,v=row
            if (p,s) not in targets:continue
            w,r=realize(H,p,s,False,False)
            assert (len(w),r)==(m,g) and identify(w)==(H,p,s,g)
            big,g1=realize(H,p,s,True,True)
            assert g1==g+a and len(big)==m+a+b and big[a:a+m]==w
            if i==0:
                text=w.translate(DIG)
                path=DATA/f"missing_{m}.txt.gz"
                if write:path.write_bytes(gzip.compress(text,compresslevel=9,mtime=0))
                assert gzip.decompress(path.read_bytes())==text
                print("First joint witness",m,p,s,u,v,hashlib.sha256(text).hexdigest())
            if reader:
                assert reader.ask("image",t,H)==(x,p)
                assert reader.ask("digits",t,1)==str(1+(k&1))
                assert reader.ask("digits",u-a,len(big)).encode()==big.translate(DIG)
            targets.remove((p,s))
        assert not targets
    finally:
        if reader:reader.close()


def save_samples(file,values,write):
    if write:
        with gzip.GzipFile(str(file),"wb",compresslevel=6,mtime=0) as f:
            f.write((CLASSES+"\n").encode())
            for r in values:f.write((",".join(map(str,r))+"\n").encode())
    with gzip.open(file,"rt") as f:
        assert next(f).strip()==CLASSES
        for r in values:assert tuple(map(int,next(f).split(",")))==r
        assert f.read()==""


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("--raw",type=Path,default=DATA/"circle31_targets.csv.gz")
    a.add_argument("--need",type=Path)
    a.add_argument("--short",type=Path,default=DATA/"minima31.csv.gz")
    a.add_argument("--request",type=Path)
    a.add_argument("--write",action="store_true")
    a.add_argument("--binary",type=Path)
    a.add_argument("--extended",action="store_true")
    a.add_argument("--inspect",action="store_true")
    args=a.parse_args()
    total,absent=zeros(args.raw,args.need)
    gaps,first,early=omitted(absent)
    samples,summary,full=scores(total,absent,gaps)
    steps=late(samples)
    if args.request or args.extended:
        before=earlier(absent,first,early,args.short)
        if args.request:request(before,args.request)
    if args.inspect:return
    compare(DATA/"circle31_summary.csv",SUMMARY,[summary],args.write)
    compare(DATA/"circle31_last.csv",FULL,[full],args.write)
    compare(DATA/"circle31_steps.csv",STEPS,steps,args.write)
    save_samples(DATA/"circle31_shared.csv.gz",samples,args.write)
    if args.binary or args.extended or args.write:check_hits(samples,steps,full,args.binary,args.write)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
