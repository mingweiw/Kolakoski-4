#!/usr/bin/env python3
"""Exact omissions at height 30. Round 24 versus two prefixes of K and W."""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import gzip
import hashlib

from verify_complexity import DATA, compare, rows
from verify_coverage import realize, identify
from verify_index import PATH
from verify_index_images import IndexReader

H=30
J=24
D=2*3**32
N=3673839902589915
RANGES="phase,seed,absent_mask,minimum,left,right"
SUMMARY=("absent,empty_families,single_families,empty,single,words,"
         "total_length,shortest,phase,seed,ties,longest")
WORDS=("phase,seed,mask,minimum,left,right,words,margin,ordinal,position,"
       "first_W,first_K,sha256")
DIG=bytes.maketrans(b"\x01\x02",b"12")


def chosen(fname,prefix):
    with gzip.open(DATA/fname,"rt") as f:
        for line in f:
            if line.startswith(prefix):
                yield tuple(map(int,line.split(",")))


def check_reference():
    assert N==next(int(r["length"]) for r in rows(DATA/"odd_circles.csv") if int(r["j"])==J)
    assert D>N
    coverage={r["word"]:int(r["prefix"]) for r in rows(DATA/"height_coverage.csv")
              if int(r["height"])==H-1}
    assert coverage.keys()=={"W","K"} and max(coverage.values())<=N
    base={int(r["h"]):r for r in rows(DATA/"tree_incidence.csv") if int(r["j"])==J}
    assert int(base[H-1]["min_count"])==4 and int(base[H]["min_count"])==0
    missing=int(base[H]["keys"])-int(base[H]["seen"])
    c=set()
    for j,h,k in chosen("tree_lost24.csv.gz","24,30,"):
        assert 0<=k<2<<H and k not in c
        c.add(k)
    assert len(c)==missing and min(c)==int(base[H]["min_key"])
    w={}
    for n,h,p,s,m,a,b in chosen("missing.csv.gz","32,"):
        assert h==H and (p,s) not in w
        w[p,s]=m,a,b
    assert len(w)==next(int(r["omitted_codes"]) for r in rows(DATA/"appearance_summary.csv")
                        if int(r["height"])==H)
    edge={int(r["key"]) for r in rows(DATA/"coverage_edges.csv") if int(r["N"])==32}
    assert all((k&~1,1+(k&1)) not in w for k in edge)
    return c,w


def read_starts(path):
    # Two raw scans of W share a driver traversal. All edges must be
    # represented elsewhere in the interior, checked by the scanner.
    out={N:set(),D:set()}
    last=(-1,-1)
    with path.open() as f:
        assert next(f).strip()=="sites,height,key"
        for line in f:
            n,h,k=map(int,line.split(","))
            assert n in out and h==H and 0<=k<2<<H and last<(n,k)
            out[n].add(k)
            last=n,k
    assert out[D] and out[D]<out[N]
    return out


def terms(mask):
    # Masks indicate absence on the circle, in W[0:N], and in W[0:D].
    a,b,c=[bool(mask&v) for v in (1,2,4)]
    yield "mask_"+str(mask)
    if a:yield "circle"
    if b:yield "prefix"
    if c:yield "larger"
    if a and b:yield "joint"
    if a and c:yield "joint_larger"


def score(file,raw):
    circle,old=check_reference()
    starts=read_starts(raw) if raw else None
    levels={int(r["height"]):r for r in rows(DATA/"height_counts.csv")}
    minimum,maximum=[int(levels[H][k]) for k in ("minimum","maximum")]
    total=int(levels[H]["words"])
    assert total==105115936455108161986
    data={}
    joint={}
    extra=[]
    last=-1,-1
    keys={}
    source=gzip.open if file.suffix==".gz" else open
    with source(file,"rt") as stream:
        assert next(stream).strip()==RANGES
        for line in stream:
            p,s,t,m,a,b=map(int,line.split(","))
            assert s in (0,1,2) and 0<=p<2<<H and p%2==0 and (p,s)>last
            assert t in (1,2,3,6,7) and a>=0 and b>=0 and minimum<=m<=m+a+b<=maximum
            last=p,s
            if s:
                k=p+s-1
                keys[k]=t
                if t&1:circle.remove(k)
                if starts:
                    if t&2:starts[N].remove(k)
                    if t&4:starts[D].remove(k)
            else:
                extra.append((p,t))
            if t&4:
                assert old.pop((p,s))==(m,a,b)
            if t&3==3:joint[p,s]=t,m,a,b
            n=(a+1)*(b+1)
            assert n*(2*m+a+b)%2==0
            for label in terms(t):
                v=data.setdefault(label,[0]*6+[maximum+1,0,0,0,0])
                v[int(s>0)]+=1
                v[2+int(s>0)]+=n
                v[4]+=n
                v[5]+=n*(2*m+a+b)//2
                if m<v[6]:
                    v[6:10]=m,p,s,1
                elif m==v[6]:
                    v[9]+=1
                v[10]=max(v[10],m+a+b)
    assert not circle and not old
    if starts:
        assert not starts[N] and not starts[D]
    assert dict(extra)=={k:v&keys[k+1] for k,v in keys.items()
                         if not k%2 and (v&keys.get(k+1,0))}
    assert all(data[name][6]<int(levels[H+1]["minimum"]) for name in
               ("circle","prefix","larger","joint","joint_larger"))
    assert data["larger"][6]==445792
    assert data["joint_larger"][4]==1247799764850
    for b,g in (("prefix","joint"),("larger","joint_larger")):
        x,y,z=(data[name][4] for name in ("circle",b,g))
        cut=(total-x-y+z,x-z,y-z,z)
        assert min(cut)>=0 and sum(cut)==total
        print(b,"both / only in prefix / only on circle / neither",*cut)
        print("First gap in the union",data[g][6:10])
    print("Masks",sorted(Counter(keys.values()).items()),"with",len(extra),"empty-terminal families")
    return [(name,*values) for name,values in sorted(data.items())],joint


def arrivals(joint):
    requests={p+j for p,s in joint for j in ((s-1,) if s else (0,1))}
    hits={}
    for h,k,r,x,width in chosen("first_hits.csv.gz","30,"):
        if k in requests:
            assert k not in hits and r>=3
            hits[k]=r,x
    return hits

def check_shared(joint,binary,extended):
    # The first-hit census covers exactly the codes needed after D.
    late={z:v for z,v in joint.items() if v[0]&4}
    hits=arrivals(late)
    edge={int(r["key"]) for r in rows(DATA/"coverage_edges.csv")
          if int(r["N"])==32 and int(r["ordinal"])<3}
    assert len(edge)==3
    out=[]
    reader=IndexReader(binary,PATH,22) if binary else None
    try:
        for j,((p,s),(mask,m,a,b)) in enumerate(sorted(late.items(),key=lambda r:r[1][1])):
            choices=[p+e for e in ((s-1,) if s else (0,1))]
            assert edge.isdisjoint(choices)
            t,z,u=min((*hits[k],k) for k in choices)
            w,g=realize(H,p,s,False,False)
            start=z-g
            assert len(w)==m and start>=D and 0<=g<m
            ascii_word=w.translate(DIG)
            if not j:
                with gzip.open(DATA/"missing_464421.txt.gz","rb") as f:
                    assert f.read()==ascii_word and m==464421
            if extended or not j:
                assert identify(w)==(H,p,s,g)
                full,gfull=realize(H,p,s,True,True)
                assert gfull==g+a and len(full)==m+a+b and full[a:a+m]==w
                if reader:
                    assert reader.ask("image",t,H)==(z,p)
                    assert reader.ask("digits",t,1)==str(1+(u&1))
                    assert reader.ask("digits",start-a,len(full))==full.translate(DIG).decode()
            out.append((p,s,mask,m,a,b,(a+1)*(b+1),g,t,z,start,start+1,
                        hashlib.sha256(ascii_word).hexdigest()))
    finally:
        if reader:
            reader.close()
    return out


def supplement(words):
    # If the shorter word is absent from the circle, then all of its
    # smooth extensions are absent there too. The maximal first start
    # therefore cannot decrease with length.
    ans=[]
    for p,s,_,m,a,b,count,g,t,z,start,kstart,_ in words:
        if m>667953:break
        if ans and start<=ans[-1][2]:
            continue
        if ans and ans[-1][0]==m:
            ans.pop()
        if ans:ans[-1][1]=m-1
        ans.append([m,667953,start,kstart,p,s])
    assert all(row[1]>=row[0] for row in ans)
    print("Supplement rows by length",ans)
    end,p,s,m,b,t,z,g=max((u+m+b,p,s,m,b,t,z,g)
                          for p,s,_,m,a,b,_,g,t,z,u,_,_ in words)
    print("Last family in W",end,p,s,m,b,t,z,g)
    return ans, (end,end+1,p,s,m,b,t,z,g)


def main():
    parser=ArgumentParser()
    parser.add_argument("--raw",type=Path,help="key CSV emitted by two_prefixes")
    parser.add_argument("--ranges",type=Path,default=DATA/"circle30_ranges.csv.gz")
    parser.add_argument("--binary",type=Path,help="word_index for literal copies")
    parser.add_argument("--extended",action="store_true")
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    summary,shared=score(args.ranges,args.raw)
    records=check_shared(shared,args.binary,args.extended)
    cover,full=supplement(records)
    compare(DATA/"circle30_summary.csv",SUMMARY,summary,args.write)
    compare(DATA/"circle30_shared.csv",WORDS,records,args.write)
    compare(DATA/"circle30_steps.csv","first_length,last_length,W_start,K_start,phase,seed",cover,args.write)
    compare(DATA/"circle30_last.csv","W_length,K_length,phase,seed,minimum,right,ordinal,position,margin",
            [full],args.write)
    print(len(shared),"joint families at equal length,",len(records),"after the larger prefix")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O")
    main()
