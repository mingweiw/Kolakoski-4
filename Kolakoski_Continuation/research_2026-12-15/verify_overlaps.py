#!/usr/bin/env python3
"""Direct checks of the two overlaps and the individual-length balance tests."""
from collections import Counter
from itertools import groupby
from pathlib import Path
import argparse

from verify_complexity import extend
from verify_coverage import direct_words

DATA=Path(__file__).parent/"data"
A,B=b"\1",b"\2"


def bias(w):
    return 2*sum(w)-3*len(w)


def cells(end):
    for seed in (b"",A,B):
        for c in (1,2):
            w=extend(seed,c,True)
            l=2 if seed==B else 1
            r=len(w)-l
            yield from propagate(end,w,l,r)


def propagate(end,w,l,r):
    if r-l+2>end:return
    assert 0<l<=r<len(w)
    yield w,l,r
    for c in (1,2):
        z=extend(w,c,True)
        yield from propagate(end,z,sum(w[:l]),sum(w[:r])+2)


def rectangle(L,R,n):
    words=[Counter() for i in L]
    left=Counter()
    right=Counter()
    for w,l,r in cells(n+1):
        I=w[l:r]
        t=len(I)
        for x in range(1,min(l,n-t)+1):
            u=w[l-x:r]
            assert u in R[len(u)]
            left[u]+=1
        for y in range(1,min(len(w)-r,n-t)+1):
            v=w[l:r+y][::-1]
            assert v in R[len(v)]
            right[v]+=1
        for x in range(1,min(l,n-t-1)+1):
            u=w[l-x:r]
            for y in range(1,min(len(w)-r,n-t-x)+1):
                v=w[l:r+y]
                z=w[l-x:r+y]
                assert len(z)==t+x+y
                assert bias(z)==bias(u)+bias(v)-bias(I)
                words[len(z)][z]+=1
    expect=Counter({w:2 for m in range(1,n+1) for w in R[m]})
    assert left==expect and right==expect
    for m in range(2,n+1):
        assert words[m]==Counter(L[m])
        energy=sum((abs(bias(v))+1)**2 for t in range(1,m) for v in R[t])
        assert sum(abs(bias(w))**3 for w in L[m])<=90*m*energy
    print("Each right-special side occurs exactly twice, through length",n)
    print("Rectangles gave",sum(len(c) for c in words),"distinct words")


def descendants(L,R,n):
    for m in range(1,n):
        for j in range(m+1,n+1):
            # Right-special paths first prepend digits, then start a
            # fresh right extension with 2 and thereafter prefer 1.
            paths={v:v for v in R[m]}
            seen=set()
            for t in range(m,j):
                for v,w in paths.items():
                    a=w+B
                    while len(a)<j:
                        a+=A if a+A in L[len(a)+1] else B
                    assert v in a and a in L[j] and a not in seen
                    seen.add(a)
                paths={v:A+w if A+w in R[t+1] else B+w for v,w in paths.items()}
                assert set(paths.values())<=R[t+1]
            assert len(seen)==(j-m)*len(R[m])<=len(L[j])
    print("Distinct descendants of right-special words for every length pair")


def window_laws(L,R,end):
    from verify_bulk import hist
    strong=[{v for v in a if A+v in b and B+v in b} for a,b in zip(R,R[1:])]
    for k in range(1,7):
        expected=Counter(L[k])
        total=Counter(L[k])
        # At each length add the next term of each of the three sums,
        # keeping cumulative coefficients as well as their differences.
        r=Counter()
        b=Counter()
        for n in range(k,end+1):
            f,p,_=hist(L[n],k)
            assert p==expected and total==f
            if n==end:break
            add=hist(R[n],k)[1]
            expected+=add
            r+=add
            total+=Counter(L[k])+r+Counter({w[::-1]:z for w,z in r.items()})+b
            b+=hist(strong[n],k)[0]
    print("Exact vector decompositions for all windows through six digits")


def local_tests(L,R,n):
    result=[]
    for m in range(1,n+1):
        # Perfectly centered test at lengths divisible by 3.
        j=3*(m//2+1)
        sq=sum(bias(v)**2 for v in R[m])
        change=sum(sum(a!=b for a,b in zip(w,w[1:])) for w in L[m])
        d=3*change-2*(m-1)*len(L[m])
        if j<=n:
            box=sum(max(0,abs(bias(v))-abs(2*j-4-3*t))
                    for t in range(1,j) for v in R[t])
            assert sq<=64*len(R[m])+32*box
        # A pointwise upper bound via strong nodes and their fresh paths.
        if m>1:
            bsum=0
            for t in range(1,m):
                bsum+=sum(abs(bias(w))**3 for w in R[t] if A+w in R[t+1] and B+w in R[t+1])
            total=sum(bias(w)**2 for t in range(1,2*m+1) for w in R[t]) if 2*m<=n else None
            if total is not None:assert bsum<=3*total
        result.append((m,len(L[m]),sum(bias(w)**2 for w in L[m]),len(R[m]),sq,d))
    for m,p,energy,r,sq,d in result:
        if m>1:
            for w in L[m]:
                runs=[len(list(b)) for a,b in groupby(w)]
                l=int(runs[0]==1)
                h=int(runs[-1]==1)
                v=bytes(runs[l:len(runs)-h])
                assert 3*(len(runs)-1)-2*(m-1)==-bias(v)+l+h-1
        for j in range(2,n+1):
            z=2*j-4-3*m
            extra=2*len(R[2*(j//3)]) if j%3==2 else 0
            assert 3*sq<=48*z*z*r+64*(result[j-1][-1]+extra)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    end=64 if a.extended or a.write else 30
    L=[{b""}]+list(direct_words(end+1))
    R=[{v for v in x if v+A in y and v+B in y} for x,y in zip(L,L[1:])]
    rectangle(L,R,end)
    descendants(L,R,min(end,30))
    window_laws(L,R,end)
    row=local_tests(L,R,end)
    head="n,words,word_squares,right,right_squares,residual"
    raw=head+"\n"+"".join(",".join(map(str,r))+"\n" for r in row)
    path=DATA/"bulk_balance.csv"
    if a.write:path.write_text(raw)
    assert path.read_text().startswith(raw)
    print("Verified empirical second moments, last row",row[-1])


if __name__=="__main__":
    if not __debug__:raise SystemExit("Keep assertions enabled")
    main()
