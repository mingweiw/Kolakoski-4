#!/usr/bin/env python3
"""Read the forward detector literally and compare with whole shifted tiles."""
from argparse import ArgumentParser
from csv import DictReader
from itertools import groupby, product
from pathlib import Path
from verify_cut_walk import word

HERE = Path(__file__).resolve().parent
PAIRS = tuple(product((1,2),repeat=2))


def trim(w):
    r = [len(list(g)) for _,g in groupby(w)]
    if r and r[0]==1:
        del r[0]
    if r and r[-1]==1:
        r.pop()
    return r


def read(w,h):
    # Input is a sufficient initial segment of a smooth ray.
    digits = []
    for _ in range(h):
        if len(w)<2:
            raise ValueError("longer input needed")
        left = int(w[0]!=w[1])
        digits.append((w[1],left))
        w = trim(w)
    if not w:
        raise ValueError("longer input needed")
    return w[0],digits[::-1]


def score(instructions):
    high = 0
    for pair in PAIRS:
        a = [1,1,1]
        for c,left in instructions:
            # Build the preceding runs explicitly in reverse order.
            u,v = pair
            before = [3-c]*u+[c]*v+[3-c]
            out = [0,0,0]
            for weight,j in zip(a,(0,u,u+v),strict=True):
                for dest in (j-left,j+1-left):
                    if 0<=dest<=2:
                        out[dest] += weight
            pair = before[left:left+2]
            a = out
        high = max(high,a[0])
    return high


def tag(w,h):
    return score(read(w,h)[1])


def shifted(w,c):
    out = []
    for d in w:
        out.append(3-c)
        if d==2:
            out.append(c)
        c=3-c
    return out


def guarded(w,c):
    out = [3-c]
    for d in w:
        out.extend([c]*d)
        c = 3-c
    if w[-1]==1:
        out.append(c)
    return out


def shifted_scores(seed,colors):
    # Independent method. Propagate every site of the three adjacent
    # shifted tiles. The rightmost slice gives the scores for this key.
    scores = []
    for pair in PAIRS:
        v = [1,1,1]
        before = list(pair)
        tile = [seed]
        for c in colors:
            j = 0
            mass = [0]*(sum(before)+sum(tile)+1)
            for d,weight in zip(before+tile,v,strict=True):
                mass[j] += weight
                mass[j+1] += weight
                j += d
            before = shifted(before,3-c if len(before)%2 else c)
            tile = shifted(tile,c)
            v = mass[:-1]  # past the right cut no path can come back
            assert len(v)==len(before)+len(tile)
        scores.append(v[len(before):])
    return [max(v) for v in zip(*scores,strict=True)]


def enumerate_all(h):
    values = []
    strings = set()
    for digits in product((1,2),repeat=h+1):
        s,colors = digits[0],digits[1:]
        literal = [s]
        for c in colors:
            literal = guarded(literal,c)
        assert len(literal) < 2**(h+1)
        by_site = shifted_scores(s,colors)
        assert sum(by_site) <= 12*2**h
        for j,z in enumerate(by_site):
            w = bytes(literal[j:])
            assert w not in strings
            strings.add(w)
            seed,steps = read(w,h)
            assert seed==s and score(steps)==z
            if h:
                try:
                    read(w[:-1],h)
                except ValueError:
                    pass
                else:
                    raise AssertionError("not a shortest word")
        values.extend(by_site)
    assert len(values)==len(strings)==2*3**h
    return values


def enumerate_word(last):
    w,S = word(2**(last+1)+3**((last+2)//2)+40)
    a = [1]
    limit = 4
    for h in range(last+1):
        values = [tag(w[i:i+2**(h+1)-1],h) for i in range(1,limit)]
        assert len(a)<=len(values)
        assert all(z>=p for z,p in zip(values,a))
        if h>=2:
            assert sum(p for i,p in enumerate(a,1) if w[i]==w[i+1])==2**(h-2)
        yield values,a
        if h==last:
            break
        m = [0]*S[len(a)]
        for i,p in enumerate(a,1):
            m[S[i]-1] += p
            m[S[i]-2] += p
        a = m
        limit = S[limit]-1


def step(state,weights,c,left):
    u,v,d = state
    assert left or d==2
    before = [3-c]*u+[c]*v+[3-c]
    new = (*before[left:left+2],3-c if left else c)
    nxt = [0,0,0]
    for weight,j in zip(weights,(0,u,u+v),strict=True):
        for e in (j-left,j+1-left):
            if 0<=e<=2:
                nxt[e] += weight
    return new,tuple(nxt)


def valid(state,weights,M,L):
    u,v,d = state
    x,y,z = weights
    assert len(set(state))==2
    if u==v:
        return x<=M and y+z<=M and max(y,z)<=L
    if u==d:
        return max(x,y)<=L and z<=M
    return max(x,y)<=M and x+y<=M+L and z<=L


def fibonacci():
    # Check both initializations and all the half-integral points
    # needed for the scaled invariant, including the two endpoints.
    tests = 0
    for state in product((1,2),repeat=3):
        for c in (1,2):
            for left in range(2-state[-1],2):
                for w in ((1,0,0),(0,1,0),(0,0,1),(1,1,1)):
                    t,a = step(state,w,c,left)
                    M = 1 if sum(w)==1 else 2
                    assert valid(t,a,M,M)
                    tests += 1
                if len(set(state))==1:
                    continue
                for L in range(3):
                    for w in product(range(3),repeat=3):
                        if valid(state,w,2,L):
                            t,a = step(state,w,c,left)
                            assert valid(t,a,2+L,2)
                            tests += 1
    for m,t,w,c,b in ((2,(1,1,2),(1,1,1),1,1),(1,(1,2,2),(1,0,0),2,0)):
        t,w=step(t,w,c,b)
        assert t==(1,2,2) and w[:2]==(m,m)
        a,z = m,m
        for h in range(2,101):
            a,z = a+z,a
            assert step(t,w,1,1)[1][0]==a
            t,w=step(t,w,1 if h%2==0 else 2,int(h%2==0))
    print("Fibonacci bound",tests,"local cases, sharp paths through 100",flush=True)


def rows(path):
    with path.open() as f:
        return [{k:int(v) for k,v in r.items()} for r in DictReader(f)]


def check(values,r):
    z = r["threshold"]
    assert (len(values),max(values),sum(values),sum(p>=z for p in values))==(
        r["slots"],r["peak"],r["score_sum"],r["above"])


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=HERE/"data")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--word",type=str)
    p.add_argument("--height",type=int)
    a = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if a.word is not None or a.height is not None:
        if not a.word or set(a.word)-set("12") or a.height is None or a.height<0:
            p.error("give a nonnegative --height and a smooth --word in 1 and 2")
        h=a.height
        value=tag(list(map(int,a.word)),h)
        print("score",value,"marked",value*1481**h>=2000**h)
        return
    fibonacci()
    fib = [1,1]
    for _ in range(42):
        fib.append(sum(fib[-2:]))
    data = rows(a.data/"walk_words.csv")
    all_keys = rows(a.data/"walk_all.csv")
    base = rows(HERE/"data"/"cut_walk.csv")
    assert len(data)==len(base)==43 and len(all_keys)==18
    for group in (data,all_keys):
        for h,r in enumerate(group):
            z = r["threshold"]
            assert h==r["h"] and (z-1)*1481**h<2000**h<=z*1481**h
            m,t = r["slots"],r["above"]
            assert m<=r["score_sum"]<=m*r["peak"]
            assert 0<=t<=m and t*z<=r["score_sum"]
            assert r["peak"]<=(2 if h else 1)*fib[h]
            if group is all_keys:
                assert r["peak"]==(2 if h else 1)*fib[h]
                assert m==2*3**h and r["score_sum"]<=24*4**h
            else:
                assert r["score_sum"]<=36*2**h
                assert r["support"]==base[h]["sites"]<=m
                assert r["paths"]==base[h]["paths"]==2**h
                assert r["path_peak"]==base[h]["peak"]<=min(fib[h],r["peak"])
                assert 0<=r["heavy"]<=r["marked"]<=min(t,r["support"])
                assert r["heavy"]*z<=r["heavy_paths"]<=r["marked_paths"]<=2**h
    n,m = (9,12) if a.extended else (6,9)
    total = 0
    for h in range(n+1):
        values=enumerate_all(h)
        check(values,all_keys[h])
        total += len(values)
    print("complete forward codes",total,"through",n,flush=True)
    count=0
    for h,(values,paths) in enumerate(enumerate_word(m)):
        r=data[h]
        check(values,r)
        z=r["threshold"]
        assert sum(p>=z for p in values[:len(paths)])==r["marked"]
        assert sum(q for p,q in zip(values,paths) if p>=z)==r["marked_paths"]
        assert sum(q>=z for q in paths)==r["heavy"]
        assert sum(q for q in paths if q>=z)==r["heavy_paths"]
        count += len(values)
    print("literal sites",count,"through",m,flush=True)


if __name__=="__main__":
    main()
