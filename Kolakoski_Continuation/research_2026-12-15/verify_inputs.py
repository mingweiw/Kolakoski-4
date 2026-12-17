#!/usr/bin/env python3
"""Finite checks of the countable-group calculations and the spaced bit action."""
import argparse
from collections import deque
from itertools import product
from functools import lru_cache

from verify_conjugacy import alphabet, exp, image, mul, pair, read, realize, sections
from verify_group import decoder

P = (1,2)


def one(h):
    return tuple(range(1 << h))


def flip(h):
    return tuple(i ^ int(h>0) for i in one(h))


@lru_cache(None)
def Y(h):
    return pair(*alphabet(P,h-1)) if h else (0,)


def words(h):
    x,z = alphabet(P,h)
    if h<=8:
        assert x == tuple(decoder(h,1,*P)) and z == tuple(decoder(h,2,*P))
    a = mul(z,exp(x,-1))
    f = mul(exp(a,-1),x)
    assert (a,f) == (Y(h),flip(h))
    b = mul(f,a,f)
    t = mul(a,exp(b,-1),a)
    assert t == pair(flip(h-1),mul(exp(Y(h-1),3),flip(h-1)))
    u = exp(t,2)
    v = exp(mul(b,exp(a,-1),b),2)
    assert v == mul(f,u,f)
    assert sections(u)[0] == sections(v)[1] == one(h-1)
    assert mul(a,exp(b,-1)) == pair(exp(Y(h-1),-1),Y(h-1))
    for left,right in [(a,b),(b,a),(mul(a,b),mul(b,b,a))]:
        r,s = image(u,left),image(v,right)
        assert mul(r,s) == mul(s,r)
    if h>=5:
        assert u != one(h)


def normal(w):
    # a^3 = b^(-3) is central. Store a central exponent then alternating
    # nonzero powers modulo 3, without invoking any extra relations.
    z, stack = 0, []
    for letter in w:
        l = letter.lower()
        k = 1 if l==letter else -1
        if stack and stack[-1][0]==l:
            k += stack.pop()[1]
        q,r = divmod(k,3)
        z += q*(1 if l=="a" else -1)
        if r:
            stack.append((l,r))
    return z,stack


def quotient():
    assert normal("aBa"*2) == normal("a"*6+"a"+"BA"*2+"A")
    assert normal("bAb"*2) == normal("b"*6+"b"+"AB"*2+"B")
    # A concrete order-12 group attaining the triangle presentation bound.
    a = (1,2,0,3)
    t = (1,0,3,2)
    b = mul(exp(a,-1),t)
    assert exp(a,3) == exp(b,3) == exp(mul(a,b),2) == one(2)
    x,y = image(t,a),image(t,exp(a,2))
    assert mul(t,x,y) == one(2) and mul(x,y)==mul(y,x)
    todo,seen = deque([one(2)]),{one(2)}
    while todo:
        v = todo.popleft()
        for g in a,b:
            w = mul(v,g)
            if w not in seen:
                seen.add(w)
                todo.append(w)
    assert len(seen)==12


@lru_cache(None)
def action(name,h,alt=False):
    if h==0:
        return (0,)
    k=h-1
    if name=="T":
        g = pair(flip(k),mul(exp(Y(k),3),flip(k)))
    elif name=="P":
        g = pair(one(k),realize(P,k,24,0))
    elif name=="Q":
        g = pair(action("P",k),realize(P,k,10,-24))
    elif name=="J":
        g = pair(action("V",k),action("Q",k))
        if alt:
            g = image(g,flip(h))
    else:
        x = action(dict(V="T",B="J",S="B")[name],k,alt)
        g = pair(x,exp(x,-1))
    A,B = dict(T=(1,3),V=(0,-2),P=(8,24),Q=(6,2),J=(2,6),B=(0,-4),S=(0,0))[name]
    if alt and name=="J":
        B = -B
    m = 1 << (h//2)
    assert read(P,g) == (0,A % m,B % m)
    return g


def spaced(h):
    l = (h+2)//3
    encode = [sum(((u>>j)&1) << (3*j) for j in range(l)) for u in range(1<<l)]
    for i in range(l):
        r = max(0,3*i-5)
        for prefix in range(1 << i):
            if i==0:
                g=flip(h)
            else:
                last = bool((prefix >> (i-1)) & 1)
                x = action("J" if i==1 else "S",h-r,last)
                left = encode[prefix] % (1 << r)
                g = tuple((left+(x[v>>r]<<r)) if v%(1<<r)==left else v
                          for v in range(1 << h))
            read(P,g)
            for j,k in enumerate(encode):
                changed = (j ^ (1<<i)) if j%(1<<i)==prefix else j
                assert g[k] == encode[changed]
    return (1<<l)-1


def identities():
    # Evaluate all reduced two-letter words through seven on the full
    # depth-three binary action. The eighth power is a common identity.
    group = [(0,)]
    for h in range(1,4):
        group = [mul(pair(x,y),g) for x,y,g in product(group,group,(one(h),flip(h)))]
    assert len(group)==128 and all(exp(g,8) == one(3) for g in group)
    pending = {w for n in range(1,8) for w in product((1,2,-1,-2),repeat=n)
               if all(x != -y for x,y in zip(w,w[1:]))}
    count = len(pending)
    for a,b in product(group,repeat=2):
        row = [None,a,b,exp(b,-1),exp(a,-1)]
        pending = {w for w in pending if mul(*(row[j] for j in w))==one(3)}
        if not pending:
            return count
    raise AssertionError(next(iter(pending)))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    args = p.parse_args()
    last = 15 if args.extended else 10
    quotient()
    flips = 0
    for h in range(1,last+1):
        words(h)
        flips += spaced(h)
    print("Section words, triangle calculation, and",flips,"local flips through depth",last)
    print(identities(),"nonidentities on the full depth-three binary action")
