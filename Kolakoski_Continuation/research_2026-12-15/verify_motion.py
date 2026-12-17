#!/usr/bin/env python3
"""Movement, positive integer section data and independent prefix tests."""
import argparse
from collections import Counter,defaultdict
import csv
from functools import lru_cache
from itertools import accumulate
from pathlib import Path

from verify_complexity import extend
from verify_group import build,decoder
from verify_probes import code


def valuation(a):
    return (a&-a).bit_length()-1 if a else 10**9


def check_small():
    count=0
    for h in range(2,7):
        N=1<<h
        minima=[{},{}]
        for g,(a,b) in build(h,1,2).items():
            moved=sum(x!=v for x,v in enumerate(g))
            r,t=valuation(a),valuation(b)
            if r!=t and h>=2*min(r,t)+1:
                assert (moved<<min(r,t))>=2*N
            for u,d in zip((a,b),minima):
                m=1<<(h//2)
                key=u%m
                d[key]=min(d.get(key,N),moved)
            count+=1
        for d in minima:
            assert d=={u:N>>valuation(u) for u in range(m)}
    return count


def tree(depth,r,C,M=1001):
    # Construct sibling data as a pair. mode=0 active, 1 intermediate,
    # 2 unregulated. The sign of a chosen high branch can be reversed.
    def node(i,n,a,b,mode):
        assert 0<=i<=depth and a>0
        assert abs(2*a-3*n)*100<=2*n
        assert a%2==b%2
        x,y=(3*a-b)//2,(3*a+b)//2
        for j,z in enumerate((x,y)):
            parity_count=(n+1-j)//2
            parity_sum=(a+(1-2*j)*b)//2
            assert 2*a-parity_sum==z
            assert parity_count<=parity_sum<=2*parity_count
        if i==depth:
            return int(n%2)
        if mode==0:
            H=r+C+i//2
            assert n%2==a%2==0
            assert sorted((valuation(x),valuation(y)))==[valuation(a),H]
            z,w,new=0,0,1
        elif mode==1 and x%2==0:
            assert a%2==0 and x==y
            z=high(x,r+C+(i+1)//2)
            w,new=-z,0
        else:
            if mode==1:
                assert x==y and x%2==1 and a%2==0
            if a%2:
                z,w=(1,2) if x%2 else (2,1)
            else:
                z=x%2
                w=-z
            new=2
        assert z+w==3*(a%2)
        u=node(i+1,a,x,z,new)
        v=node(i+1,a,y,w,new)
        return (1<<(depth-i)) if n%2 else u+v
    def high(a,H):
        l=1<<(H+1)
        return (l-3*a+l)%(2*l)-l
    a=3*M*(1<<r)
    hits=node(0,2*M*(1<<r),a,high(a,r+C),0)
    assert (hits<<(r+C)) <= (2**C+2)*(1<<depth)
    if depth>=2*r+1:
        assert (hits<<r)>=(1<<depth)
    return (2<<(depth))-1


def literal_ratios(last):
    # Exhaust the moving fraction when the height can still be enumerated.
    # Beyond that, follow the actual branch and use lower bounds at siblings.
    count=0
    for first in (1,2):
        W=b"\2"
        while len(W)<100*last:
            W=extend(W,2)
        if first==1:
            W=b"\1"+W
        S=[0,*accumulate(W)]
        for n in range(1,last+1):
            A=S[n]
            h=2*A.bit_length()
            den=1<<min(h,8)
            acts=tuple(range(den))
            # Cache the products at the eight-bit level in the outer function.
            if n==1:
                table={a:decoder(8,a,1,2) for a in (1,2)}
                perm=bytes(range(256))
            perm=perm.translate(table[W[n-1]])
            move=sum(x!=perm[x]%den for x in acts)
            r=valuation(A)
            if h<=8 or 2*r+2<=8:
                assert move*(1<<r)>=den
            j,x=0,A
            while j<r and 2*S[x]==3*x and x<last*40:
                j+=1
                x=S[x]
                count+=1
                if 2*r+2<=8:
                    assert move*(1<<r)>=2*j*den
    return count


DATA=Path(__file__).resolve().parent/"data"
ONE=bytes(range(256))


def rev(p):
    out=bytearray(256)
    for i,x in enumerate(p):
        out[x]=i
    return bytes(out)


def literal_prefixes(last):
    # Full 256-letter permutations, products in the forward direction.
    # Allow EVERY identity at level six, then measure movements exactly.
    # For each 16-letter block invert its individual nonempty prefix products.
    gens={i:decoder(8,i,1,2) for i in (1,2)}
    strip=bytes(x%64 for x in range(256))
    @lru_cache(None)
    def block(word):
        q=ONE
        tests=defaultdict(list)
        for i,d in enumerate(word,1):
            q=q.translate(gens[d])
            inv=rev(q)
            for w,b in enumerate((ONE,rev(gens[1]))):
                goal=b.translate(inv)
                tests[goal[:64].translate(strip)].append((i,w,q))
        return q,dict(tests)
    size=2*3**last
    W=b"\2"
    while len(W)<size:
        W=extend(W,2)
    p=ONE
    out=[[],[]]
    for x in range(0,size,16):
        a,t=block(W[x:min(x+16,size)])
        for i,w,q in t.get(p[:64].translate(strip),()):
            g=(gens[1] if w else ONE).translate(p).translate(q)
            assert all(j%64==v%64 for j,v in enumerate(g))
            n=x+i+w
            assert n%2==0
            m7=sum(j!=v%128 for j,v in enumerate(g[:128]))
            if m7<32:
                assert m7 in (0,16)
                out[w].append((n,m7,sum(j!=v for j,v in enumerate(g))))
        p=p.translate(a)
    return out


def report(path,limit,quarter=None,rare=None):
    words={w for w in code(7) if 0<sum(w)<16}
    assert words=={tuple(int(x%8==k) for x in range(64)) for k in range(8)}
    observed=literal_prefixes(limit)
    with path.open() as f:
        table=list(csv.DictReader(f))
    prior={}
    assert len(table)%2==0 and len(table)>=2*(limit+1)
    for i,row in enumerate(table):
        name=row.pop("word")
        k,w=divmod(i,2)
        assert name=="WK"[w]
        d={j:int(v) for j,v in row.items()}
        last=2*3**k+w
        assert (d["N"],d["length"])==(k,last)
        hist=[d[f"m{j}"] for j in range(0,257,16)]
        assert d["hits"]==sum(hist)
        assert d["first"]%2==d["last"]%2==d["sum_mod64"]%2==0
        assert 0<=d["sum_mod64"]<1<<64
        assert 0<=d["first"]<=d["last"]<=last
        if w in prior:
            old=prior[w]
            assert all(d[f"m{j}"]>=old[f"m{j}"] for j in range(0,257,16))
            if old["hits"]:
                assert old["first"]==d["first"]
            if old["hits"]<d["hits"]:
                assert d["last"]>old["length"]
        prior[w]=d
        if k<=limit:
            events=[(n,v) for n,u,v in observed[w] if n<=last and not u]
            freq=Counter(v for n,v in events)
            assert len(events)==d["hits"]
            assert (sum(n for n,_ in events)%(1<<64))==d["sum_mod64"]
            assert (events[0][0] if events else 0)==d["first"]
            assert (events[-1][0] if events else 0)==d["last"]
            assert [freq[v] for v in range(0,257,16)]==hist
    print("Direct prefix comparison through",2*3**limit,"and checked summary through",last-1)
    if quarter:
        quarter_check(path,quarter,rare,observed,limit)


def quarter_check(path,quarter,rare,observed,limit):
    with path.open() as f:
        identities=list(csv.DictReader(f))
    with quarter.open() as f:
        recorded=list(csv.DictReader(f))
    assert len(recorded)==2*len(identities)
    candidates=[[],[]]
    follow=False
    if rare:
        with rare.open() as f:
            for row in csv.DictReader(f):
                w="WK".index(row.pop("word"))
                n,d,e,*later=map(int,row.values())
                assert d in (0,16) and e in range(0,64,4) and 2*d<=e
                follow=bool(later)
                if follow:
                    f9,f10=later
                    assert 4*e<=2*f9<=f10<=1024
                else:
                    f9=f10=None
                assert n>0 and n%2==0 and (not candidates[w] or n>candidates[w][-1][0])
                candidates[w].append((n,d,e,f9,f10))
    old={}
    for i,row in enumerate(recorded):
        k,slot=divmod(i,4)
        d,w=16*(slot//2),slot%2
        assert row["word"]=="WK"[w] and int(row["moved7"])==d
        if not d:
            for field,value in identities[2*k+w].items():
                assert row[field]==value
        t={key:int(value) for key,value in row.items() if key!="word"}
        end=2*3**k+w
        assert (t["N"],t["length"])==(k,end)
        hist=[t[f"m{j}"] for j in range(0,257,4)]
        assert t["hits"]==sum(hist) and min(hist)>=0 and not any(hist[:d//2])
        assert 0<=t["sum_mod64"]<1<<64 and 0<=t["first"]<=t["last"]<=end
        assert not ((t["first"]|t["last"]|t["sum_mod64"])&1)
        if slot in old:
            before=old[slot]
            assert all(t[f"m{j}"]>=before[f"m{j}"] for j in range(0,257,4))
            if before["hits"]:
                assert before["first"]==t["first"]
            if t["hits"]>before["hits"]:
                assert t["last"]>before["length"]
        old[slot]=t
        if k<=limit:
            events=[(n,v) for n,u,v in observed[w] if n<=end and u==d]
            freq=Counter(v for _,v in events)
            assert len(events)==t["hits"]
            assert (sum(n for n,_ in events)%(1<<64))==t["sum_mod64"]
            assert (events[0][0] if events else 0)==t["first"]
            assert (events[-1][0] if events else 0)==t["last"]
            assert [freq[v] for v in range(0,257,4)]==hist
        if rare:
            vf=Counter(e for n,m,e,*_ in candidates[w] if m==d and n<=end)
            assert [vf[j] for j in range(0,64,4)]==hist[:16]
    if rare:
        if rare==DATA/"low_motion.csv":
            assert follow
        for w,c in enumerate(candidates):
            assert all(n<=old[w]["length"] for n,*_ in c)
            ids=[n for n,d,e,*_ in c if e==0]
            if old[w]["N"]==28:
                assert ids==[24463234024144]+[24881479891082]*w
                assert len(c)==[1325,1346][w]
            early=[(n,d,e) for n,d,e,*_ in c if n<=2*3**limit+w]
            assert early==[(n,d,e) for n,d,e in observed[w] if e<64]
            print("WK"[w],"candidates",len(c),"identities at eight",ids)
            if follow:
                if old[w]["N"]==28:
                    assert min(a[3] for a in c)==(208,200)[w]
                    assert min(a[4] for a in c)==(680,648)[w]
                    assert all(4*a[3]>=512 and 4*a[4]>=1024 for a in c)
                    assert [(a[3],a[4]) for a in c if a[2]==0]==[(304,792)]+[(256,792)]*w
                    if w:
                        assert [(n,u,v) for n,d,e,u,v in c if u==200 or v==648]==[
                            (4965826106536,200,648)]
                print("min 9",min((a[3] for a in c),default=512),
                      "min 10",min((a[4] for a in c),default=1024))
    print("Quarter scan checked at",len(recorded)//4,"endpoints")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    parser.add_argument("--data",type=Path,default=DATA/"prefix_motion.csv")
    parser.add_argument("--direct",type=int)
    parser.add_argument("--quarter",type=Path)
    parser.add_argument("--rare",type=Path)
    args=parser.parse_args()
    if args.data==DATA/"prefix_motion.csv" and args.quarter is None:
        args.quarter=DATA/"quarter.csv"
        if args.rare is None:
            args.rare=DATA/"low_motion.csv"
    assert not args.rare or args.quarter
    print("Group actions for movement minima",check_small())
    print("Nodes with positive length labels",sum(tree(16 if args.extended else 12,r,c)
          for r in (1,2,3,5) for c in (1,2)))
    print("Exact prefix-ratio stretches",literal_ratios(10000 if args.extended else 1000))
    report(args.data,args.direct or (16 if args.extended else 11),args.quarter,args.rare)
