#!/usr/bin/env python3
"""Minimum spacing of initial blocks in arbitrary smooth hierarchies."""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from fixed_stems import smooth
from canonical_cycle import circle, depth_for
from verify_complexity import DATA, rows, compare, extend

HEADER = "h,from_length,through_length,driver_min,driver_exact,raw_min,raw_exact,excluded_from,tail_min"


def inputs():
    bounds = []
    for r in rows(DATA/"slope_summary.csv"):
        bounds.append(tuple(int(r[k]) for k in ("h","q","max_charge","interval_error_xq")))
    for r in rows(DATA/"fixed_summary.csv"):
        if r["mode"]=="final_fixed" and int(r["h"])==35:
            h,q,a,b = (int(r[k]) for k in ("h","q","complete_error_xq","boundary_error_ceil"))
            bounds.append((h,q,a,a+b*q))
    assert {h for h,q,a,b in bounds}=={12,28,35}
    return bounds


def lower(d,h,const):
    for j in range(h):
        d = max(ceil(F(4*d,3)),
                *(ceil(F((3*q-1)*d-(a if j>=k else b),2*q)) for k,q,a,b in const))
    return d


def literal(d,stop,rows_to_test):
    h,_ = depth_for(d+1)
    s = bytes(circle(h,other=True))
    size = len(s)
    s += s[:d]
    fields = {}
    for j in range(2,d+1,2):
        candidates = sorted({s[i:i+j] for i in range(size) if s[i]==s[i+j]==2})
        for w in candidates:
            x = w
            for t in range(1,stop+1):
                if len(x)%2:
                    break
                x = extend(x,2)
                fields.setdefault(t,[]).append((len(x),w))
    for t,r in rows_to_test.items():
        if t>stop:
            continue
        pool = fields[t]
        assert int(r["through"])>=d
        length,driver = min(pool)
        # This small circle has no contribution from the longer lags.
        assert length==int(r["minimum"]) and len(driver)==int(r["lag"])
        assert "".join(map(str,driver))==r["driver"]
        assert sum(l==length for l,w in pool)==int(r["ties"])
    print(f"Checked minima through height {stop} independently on lags through {d}.")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    p.add_argument("--source",default=DATA/"spacing_distance.csv",type=Path)
    a = p.parse_args()
    b = {int(r["t"]):int(r["match"]) for r in rows(DATA/"odd_matches.csv")}
    const = inputs()
    exact = {int(r["h"]):r for r in rows(a.source)}
    maxima = {int(r["lag"]):int(r["max_h"]) for r in rows(DATA/"initial_spacing.csv")}
    assert list(exact)==list(range(1,28)) and max(maxima)>=1024
    assert list(maxima)==list(range(2,max(maxima)+1,2))
    assert 513<=next(int(r["minimum"])+1 for r in rows(DATA/"strong_levels.csv") if r["j"]=="12")
    from verify_coverage import identify
    from verify_boxes import refine
    upper,record=refine()
    assert max(upper)>=max(maxima) and min(record)==24
    for j,u in maxima.items():
        assert u<16 and not upper[j] or upper[j]==u
    output = []
    for h in range(1,max(b)):
        tested = maxima if h<=27 else upper
        d = next((j for j,t in tested.items() if t>=h),max(tested)+2)
        known = h in exact
        if h in exact:
            line = exact[h]
            w = line["driver"]
            m,l,k,n,u = (int(line[q]) for q in ("minimum","lag","ties","count","through"))
            assert u==512 and d<=l==len(w)<=u and n>=k>=1
            assert maxima[l]>=h and w[0]=="2" and smooth(w+"2")
            s = bytes(map(int,w))
            height = h + identify(s+b"\x02")[0]
            assert (height <= 31) == (h <= 21)
            for j in range(h):
                assert len(s)%2==0
                if not a.extended and len(s)>500_000:
                    break
                s = extend(s,2)
            else:
                assert len(s)==m
            outside = next((j for j,t in maxima.items() if j>u and t>=h),max(maxima)+2)
            tail = lower(outside,h,const)
            assert m<tail, (h,l,m,outside,tail)
        elif h in record:
            r=record[h]
            outside=max(upper)+2
            assert int(r["from_lag"])==outside
            m=int(r["minimum"])
            assert int(r["lag"])>=d and upper[int(r["lag"])]>=h
            tail=lower(outside,h,const)
            assert int(r["tail_min"])==tail and int(r["exact"])==int(m<tail)
            known=m<tail
            m=min(m,tail)
        else:
            outside = d
            m = tail = lower(d,h,const)
        output.append((h,b[h],b[h+1]-1,d,int(d in tested),m,int(known),outside,tail))
    assert all(y[5]>x[5] for x,y in zip(output,output[1:]))
    literal(86 if a.extended else 32,18 if a.extended else 10,exact)
    compare(DATA/"spacing_bounds.csv",HEADER,output,a.write)
    from spacing_example import TABLE, driver as reconstruct
    assert TABLE[0][:4]==(0,1,1,1) and reconstruct(TABLE[0])==b"\x02\x02"
    for item in TABLE[1:]:
        h,n,g,d=item[:4]
        assert (n,g)==(output[h-1][2],output[h-1][5]) and output[h-1][6]
        v=exact[h] if h in exact else record[h]
        assert d==int(v["lag"]) and reconstruct(item)==bytes(map(int,v["driver"]+"2"))
    size=sum(t[6] for t in output)
    assert len(TABLE)==size+1
    print(f"{size} attained minima, {len(output)-size} lower bounds.")


if __name__=="__main__":
    main()
