#!/usr/bin/env python3
"""First complete prefixes for windows of marked addresses, using ordinary cut records."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from early_cuts import Sums
from verify_complexity import DATA,rows,compare,extend
from verify_coverage import tile,realize
from appearance import groups,HITS,CODES,small
from verify_index import PATH
from verify_index_images import IndexReader

SUMMARY="h,n,collar,max_height,raw_last,retained,fitting,marked_last,prefix_W,prefix_K,terminal_height,phase,seed,ordinal,cut,min_marked,left_extra,right_extra,offset"
DIG=bytes.maketrans(b"\1\2",b"12")


def collars(through):
    def tree(w,d):
        if d<=through:
            c[d]=max(c[d],len(w))
            if d<through:
                for a in (1,2):
                    tree(bytes([3-a])+extend(w,a),d+1)
    c=[0]*(through+1)
    tree(b"",0)
    return c


def tasks():
    c=collars(14)
    init=[r for r in rows(DATA/"appearance.csv") if r["word"]=="W"]
    limits={k:int(v["minimum"])+1 for k,v in
            enumerate(rows(DATA/"strong_levels.csv"),1)}
    for h,n in [(h,2*3**h) for h in range(1,12)]+[(h,10**6) for h in range(1,15)]:
        assert 2**h<n
        z=next(v for v in init if n<=int(v["through_length"]))
        assert n>=int(z["from_length"])
        H=next(i for i,t in limits.items() if n+2*c[h]<=t)
        assert h<H<=31
        yield (h,n,c[h],H,int(z["last_start"]))


def prune(todo):
    """Retain every combined code which might set a new record."""
    by=defaultdict(list)
    for h,n,c,K,F in todo:
        for H in range(h+1,K+1):
            by[H].append((h,n,c,K,F))
    upper={int(z["height"]):int(z["first_missing"]) for z in rows(DATA/"appearance_summary.csv")}
    found=defaultdict(list)

    def test(code,hit):
        H,phase,seed,m,a,b,g,w=code
        p,z,width=hit
        for h,n,c,K,F in by[H]:
            if z-g+c>=F and m<=n+2*c:
                found[h,n].append((H,phase,seed,m,g,p,z))

    sample=Sums()
    sample.generate(250000)
    for H in range(2,13):
        for code,hit,_ in small(H,sample.letters):
            test(code,hit)
    a=groups(DATA,"first_hits.csv.gz",HITS)
    b=groups(DATA,"appearance_codes.csv.gz",CODES)
    for (H,raw),(K,codes) in zip(a,b,strict=True):
        assert H==K
        D=2*3**(H+2)
        for h,n,c,_,F in by[H]:
            assert n+2*c<upper[H] or F>D, (h,n,H,F,D,upper[H])
        hits={k:(t,x,w) for i,k,t,x,w in raw}
        count=0
        for code in codes:
            j,ph,s=code[:3]
            assert j==H
            first=hits[ph+s-1] if s else min(hits[ph],hits[ph+1])
            test(code,first)
            count+=1
        record=next(z for z in rows(DATA/"appearance_summary.csv") if int(z["height"])==H)
        assert count==int(record["omitted_codes"])+int(record["short_codes"])
        assert len(hits)==int(record["keys"])
        if H==max(by):
            break
    assert H==max(by)
    return found


def marked(h,t):
    H,ph,s,m,g,p,z=t
    d=H-h
    v,skip=realize(d,ph&((2<<d)-2),s,False,False)
    assert len(v)>=2
    driver=v
    lead=0
    for i in range(h):
        color=(ph>>(d+i+1)&1)^(skip&1)
        lead|=color<<i
        skip+=v[:skip].count(2)
        v=extend(v,1+color)
    A=tile(h,2*lead+driver[0]-1)[0]
    # Track the final tile independently, since a whole expanded
    # last letter need not contain an odd number of lower digits.
    b=len(driver)-1
    f=driver
    for i in range(h):
        color=1+(lead>>i&1)
        b+=f[:b].count(2)
        f=extend(f,color)
    assert f==v
    B=len(f)-b
    L=g-skip+A-1
    R=m-g+skip-len(v)+B-1
    r=len(v)-A-B+2
    start=z-skip+A-1
    assert r==m-L-R and start==z-g+L
    return r,start,L,R,A-1,v[A-1:len(v)-B+1]


def check(todo,found,reader):
    seed=Sums()
    seed.generate(1200000)
    K=b"\1"+seed.letters
    out=[]
    for h,n,c,M,F in todo:
        valid=[]
        for t in found[h,n]:
            H,ph,s,m,g,p,z=t
            r,x,L,R,o,w=marked(h,t)
            assert 0<=L<=c and 0<=R<=c
            if r<=n and x>=F:
                valid.append((x,t,r,L,R,o,w))
        assert valid, (h,n,F)
        start,t,r,L,R,o,w=max(valid)
        H,ph,s,m,g,p,z=t
        assert len(w)==r
        print("candidate",h,n,"retained",len(found[h,n]),"fitting",len(valid),"last",start,
              "later by",start-F,"minimal",r,"H",H,flush=True)
        # Exclude an earlier compatible cut of this winning code.
        for j in range(3):
            k,_=seed.key(j,H)
            if ph==(k&~1) and (not s or s==(k&1)+1):
                raise ValueError(("initial case",h,n,t,j))
        assert p>=3 and w!=K[:len(w)]
        if reader:
            assert reader.ask("image",p,H)==(z,ph)
            if s:
                assert reader.ask("digits",p,1)==str(s)
            assert reader.ask("digits",start,r)==w.translate(DIG).decode()
        out.append((h,n,c,M,F,len(found[h,n]),len(valid),start,n+start,n+start+1,
                    H,ph,s,p,z,r,L,R,o))
    return out


def direct(summary):
    # Generate each trit from the two consecutive rows of W. Count by
    # the strings themselves, retaining no sets at heights above four.
    for rec in summary:
        h,n,c,M,F,kept,ok,start,w_end,k_end=rec[:10]
        if n!=2*3**h or h>4:
            continue
        v=Sums()
        v.generate(w_end+n+100)
        pos=v.letters[:w_end+n]
        words=bytearray(len(pos))
        for i in range(h):
            v2=bytearray()
            for digit,a in zip(pos,words):
                if digit==1:
                    v2.append(a*3)
                else:
                    v2.extend((3*a+1,3*a+2))
                if len(v2)>=len(pos):
                    break
            words=v2[:len(pos)]
        raw=bytes(2*a+d-1 for a,d in zip(words,pos))
        seen=set()
        last=-1
        for x in range(w_end+1):
            u=raw[x:x+n]
            if u not in seen:
                last=x
                seen.add(u)
        assert last==start and len(raw[x:x+n])==n
        init=bytes([0])+raw[:n-1]
        assert init in seen and raw[last:last+n]!=init
        print("Literal",h,n,"distinct",len(seen),"latest",last,flush=True)
        del seen


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--index",type=Path)
    p.add_argument("--depth",type=int,default=22)
    p.add_argument("--out",type=Path,default=DATA)
    a=p.parse_args()
    todo=list(tasks())
    print("Collars:",[(t[0],t[2]) for t in todo[-14:]],flush=True)
    f=prune(todo)
    print("Candidates after pruning:",[len(f[z[:2]]) for z in todo],flush=True)
    reader=IndexReader(a.index,PATH,a.depth) if a.index else None
    out=check(todo,f,reader)
    if reader:
        reader.close()
    if a.extended:
        direct(out)
    compare(a.out/"marked_first.csv",SUMMARY,out,a.write)
    print("Checked",len(out),"pairs of complete prefixes.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
