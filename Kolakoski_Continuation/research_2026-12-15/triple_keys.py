"""Build precise cut keys from large three-copy witnesses."""
import argparse
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

from triple_example import guarded, trimmed
from verify_complexity import DATA, compare, rows
from verify_triples import candidates, case_table, read


def key(u,j,p,left):
    """Descend the small driver and move the marked cut through its left margin."""
    chain=[]
    w=u
    while len(w)>1:
        l=int(w[0]!=w[1])
        chain.append((l,w[l]-49))
        w=trimmed(w)
    seed=w[0]-48 if w else 0
    a=0
    phi=0
    for k,(l,c) in enumerate(reversed(chain)):
        phi|=(c^(a&1))<<k
        a+=l+w.count(b"2",0,a)
        old=w
        # Only the length of this prefix is required. Read the
        # ancestor word directly so the right trim is immaterial.
        w=u
        for _ in range(len(chain)-k-1):
            w=trimmed(w)
        assert trimmed(w)==old and a<=len(w)
    assert w==u
    pre=w[:a]
    for k in range(j):
        color=(p>>k)&1
        phi|=(color^(len(pre)&1))<<(len(chain)+k)
        pre=guarded(pre,color)[1:-1]
    return len(chain)+j,2*phi,seed,left+len(pre)


def assemble():
    a=SimpleNamespace(raw=None,write=False)
    src,lift,images,windows=read(a)
    t=case_table(src)
    out=candidates(t,lift,images,windows,False)
    limits={int(r["last_n"]) for r in rows(DATA/"triple_limits.csv") if int(r["last_n"])}
    keep={(n,p) for n,p in ((int(r["to_n"]),int(r["span"])) for r in rows(DATA/"triple_records.csv"))
          if n in limits or n<=110046}
    assert limits=={n for n,_ in keep if n in limits}
    count=Counter()
    status=[]
    for span,n,g1,g2,i,h,p,left,two in out:
        if (n,span) not in keep:
            continue
        w,f,_,can=t[i]
        assert can==bool(two)
        w+=bytes([99-w[0]])*two
        H,phase,seed,off=key(w,h,p,left)
        assert H>31 and phase<2<<H
        status.append((n,H,phase,seed,off,span,g1,g2,i,h,p,left,two))
        count[n]+=1
    print(count)
    assert all(v>=2 and v%2==0 for v in count.values())
    return sorted(status)


HEAD="h,height,phase,seed,left,span,gap1,gap2,id,j,colors,margin,pair"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    compare(a.output,HEAD,assemble(),True)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
