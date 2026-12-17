#!/usr/bin/env python3
"""Find exact extrema from the smooth window census in the classical word."""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
from verify_complexity import DATA,rows,compare
from verify_circle_census import read,EXTREMES,step,size
from verify_coverage import identify,extend
from verify_index import PATH,TOP
from verify_index_images import IndexReader

KEYS="h,height,phase,seed,left,extreme,reverse,flip"
HITS="h,extreme,reverse,flip,credit,height,ordinal,driver,cut,offset,start"
DIG=bytes.maketrans(b"\1\2",b"12")


def inputs():
    for row in read(DATA/"circle_census.csv"):
        h=row["h"]
        for name,a in EXTREMES:
            c=row["phase_"+a]
            w=bytes(map(int,row["driver_"+a]))
            for rev in (0,1):
                u=w
                f=c
                if rev:
                    for i in range(h):
                        f^=((len(u)-1)%2)<<i
                        u=extend(u,1+(c>>i&1))
                    v=u[::-1]
                else:
                    v=None
                driver=w[::-1] if rev else w
                for flip in (0,1):
                    p=f^(flip<<(h-1))
                    H,phase,seed,L=identify(driver)
                    skip=L
                    u=driver
                    for i in range(h):
                        color=p>>i&1
                        phase|=(color^(L&1))<<(H+i+1)
                        L+=u[:L].count(2)
                        u=extend(u,1+color)
                    if rev:
                        assert u==(v.translate(bytes.maketrans(b"\1\2",b"\2\1")) if flip else v)
                    assert len(u)>=size(h)
                    offset=(len(u)-size(h)) if rev else 0
                    yield ((h,H+h,phase,seed,L,name,rev,flip),
                           (skip,driver,p,u,offset,row[name]))


def save(path):
    keys=[z for z,_ in inputs()]
    s=KEYS+"\n"+"".join(",".join(map(str,z))+"\n" for z in keys)
    if path:
        path.write_text(s)
    print("Requested",len(keys),"codes. Heights",sorted(Counter(z[1] for z in keys).items()))


def matches(a,requests,reader):
    low=[tuple(map(int,s.split())) for s in a.small.read_text().splitlines()]
    assert len(low)==sum(z[0][1]<=25 for z in requests)
    small=iter(low)
    high={}
    for row in rows(a.large):
        i,t,y,b,f=map(int,row.values())
        assert 1<=i<=len(requests)
        (h,k,p,seed,L,*_),_=requests[i-1]
        assert 26<=k<=29 and (seed==0 or seed==b)
        assert p==f&((2<<k)-2) and f%4==2*(1-t%2)
        if i in high:
            assert high[i][-1][0]<3 and high[i][-1][0]<t
        high.setdefault(i,[]).append((t,y,f))
    result=[]
    for i,(z,w) in enumerate(requests,1):
        h,k,p,seed,L,name,rev,flip=z
        skip,driver,c,u,offset,credit=w
        if k<=25:
            t,cut,x=next(small)
        else:
            assert high[i][-1][0]>=3
            for t,y,f in high[i]:
                assert reader.ask("image",t,31)==(y,f)
                cut,flag=reader.ask("image",t,k)
                assert flag==p
                x=cut-L
                if x>=0:
                    break
        start,ph=reader.ask("image",t,k-h)
        assert ph==p&((2<<(k-h))-2)
        d=start-skip
        assert x>=0 and d>=0 and x+L==cut
        result.append((h,name,rev,flip,credit,k,t,d,cut,offset,x+offset))
    return result


def verify(r,z,w,reader,extended):
    h,k,p,seed,L,name,rev,flip=z
    skip,driver,c,u,offset,credit=w
    level,kind,back,inv,n,H,t,d,cut,o,x=r
    assert (level,kind,back,inv,n,H,o)==(h,name,rev,flip,credit,k,offset)
    assert cut-L==x-o and t>=0 and d>=0 and cut>=t and x>=o
    assert p%4==2*(1-t%2) and c%2==1-d%2
    assert x+size(h)<=cut-L+len(u)
    if reader:
        assert reader.ask("image",t,k)==(cut,p)
        if d<=TOP:
            assert reader.ask("image",d,h)==(x-o,2*c)
        else:
            # These larger ordinals remain inside the sum directory.
            y=d
            for i in range(h):
                assert c>>i&1==1-y%2
                y=reader.ask("sum",y)
            assert y==x-o
        assert reader.ask("image",t,k-h)==(d+skip,p&((2<<(k-h))-2))
        if seed:
            assert reader.ask("digits",t,1)==str(seed)
        assert reader.ask("digits",d,len(driver))==driver.translate(DIG).decode()
        assert reader.ask("digits",x-o,len(u))==u.translate(DIG).decode()
    if extended or (not rev and not flip):
        raw=[]
        for b in driver:
            tile,c=step(h,c,b)
            raw.extend(tile)
        assert len(raw)==len(u)
        assert u==bytes(1+(v&1) for v in raw)
        counts=Counter(raw[o:o+size(h)])
        assert sum(min(int(name[-1]),v) for v in counts.values())==credit


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--keys",type=Path,help="write scanner input and stop")
    p.add_argument("--small",type=Path)
    p.add_argument("--large",type=Path)
    p.add_argument("--index",type=Path,help="word_index executable")
    p.add_argument("--depth",type=int,default=23)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    if a.keys:
        save(a.keys)
        return
    assert bool(a.small)==bool(a.large)
    assert not a.write or (a.index and a.small)
    assert not a.small or a.index
    path=DATA/"circle_locations.csv"
    reader=IndexReader(a.index,PATH,a.depth) if a.index else None
    req=list(inputs())
    if a.small:
        result=matches(a,req,reader)
        print("Read",len(result),"candidate positions.",flush=True)
    else:
        result=[tuple(v if name=="extreme" else int(v) for name,v in z.items()) for z in rows(path)]
    assert len(result)==len(req)==176
    seen=set()
    total=0
    for r,(z,w) in zip(result,req):
        verify(r,z,w,reader,a.extended)
        h,kind,rev,flip,credit,*_=r
        if not rev and not flip and h>=9:
            print(h,kind,credit,"at",r[-1],flush=True)
        total+=len(w[3])
        seen.add((h,kind,rev,flip))
    assert len(seen)==176
    if reader:
        reader.close()
        print("Compared",total,"physical digits plus the corresponding drivers.")
    compare(path,HITS,result,a.write)
    print("Verified all",len(result),"positions. Largest starting index",max(w[-1] for w in result))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
