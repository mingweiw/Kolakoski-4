#!/usr/bin/env python3
"""Export the report's charts and numeric tables from the verified CSV files."""
import argparse
from csv import DictReader
from fractions import Fraction
from math import log10, sqrt
from pathlib import Path


DATA = Path(__file__).resolve().parents[1]/"data"


def table(stem):
    with (DATA/(stem+".csv")).open() as f:
        yield from DictReader(f)


def fmt(n):
    return f"{int(n):,}".replace(",",r"\,")


def tex(out, name, value):
    print(r"\newcommand{\%s}{%%"%name,file=out)
    print(value+"%","\n}",sep="",file=out)


def number(out, name, value):
    tex(out,name,fmt(value))


def walk_chart():
    rows=[{k:int(v) for k,v in r.items()} for r in table("cut_walk")]
    assert [r["steps"] for r in rows]==list(range(43))
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    paths,sites=[],[]
    for r in rows[3:]:
        n,z,m,b=r["steps"],r["overlap_num"],r["sites"],r["paths"]
        a,c=r["above_mean"],r["above_paths"]
        assert b==1<<n and z==a*b+(b-c)*m and c*m>a*b
        x=1.23+(n-3)*.33
        paths.append(f"({x:.3f},{c/b*4:.4f})")
        sites.append(f"({x:.3f},{a/m*4:.4f})")
    for j in range(5):
        lines.append(r"\draw[Stone!22] (14.10,"+str(j)+")--(1.23,"+str(j)+
                     r") node[left,text=Stone]{"+str(25*j)+r"\%};")
    for n in (3,9,15,21,27,33,39,42):
        x=1.23+(n-3)*.33
        lines.append(r"\node[below,text=Stone] at ("+f"{x:.3f},0) {{"+str(n)+"};")
    for coords,c,label in [(paths,"Sea","Paths"),(sites,"Coral","Sites")]:
        lines.append(r"\draw[line width=1.25pt,line join=round,"+c+"] plot coordinates {"+
                     " ".join(coords)+"};")
        lines.append(r"\fill["+c+"] "+coords[-1]+
                     r" circle (2pt) node[right=3pt] {\bfseries "+label+"};")
    lines.append(r"\node[below,text=Stone] at (7.665,-.4) {Steps from index one};")
    lines.append(r"\end{tikzpicture}\end{center}")
    return "\n".join(lines)


def walk_information(out):
    from math import log
    reset=[]
    for r in table("walk_fixed"):
        h,n,k,l,i,u,z,t,v,b=map(int,r.values())
        assert n==6*2**h and 0<=l<=u<=2**h and 0<=k<=t<=n
        assert (k==n)==(l>0)
        if h>=10:
            reset.append(" & ".join(map(fmt,(h,n,k,l,u)))+r"\\")
    tex(out,"ResetRows","\n".join(reset))
    rows=list(table("walk_entropy"))
    assert [int(r["length"]) for r in rows]==list(range(21))
    coords=[]
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    for j in range(1,6):
        y=4.1-.81*(j-1)
        lines.append(r"\draw[Stone!22] (14.7,"+str(y)+")--(1.3,"+str(y)+
                     r") node[left,text=Stone]{\(10^{-"+str(j)+r"}\)};")
    for r in rows[1:]:
        n,k,z,a,b,lo,hi=map(int,r.values())
        assert k==3**n and z==336*4**n and 0<lo<hi
        x=1.3+13.4*(n-1)/19
        y=4.1+.81*(1+log10((hi-lo)/2**52))
        coords.append(f"({x:.4f},{y:.4f})")
        if n in (1,4,8,12,16,20):
            lines.append(r"\node[below,text=Stone] at ("+str(x)+",.67) {"+str(n)+"};")
    assert 10637931*2**52<lo*10**7<hi*10**7<10638007*2**52
    lines.append(r"\draw[line width=1.2pt,line join=round,Sea] plot coordinates {"+" ".join(coords)+"};")
    for c in coords:
        lines.append(r"\fill[Sea] "+c+r" circle (1.55pt);")
    lines+=[r"\node[text=Stone] at (8,0) {Number of trits};",r"\end{tikzpicture}\end{center}"]
    tex(out,"InfoChart","\n".join(lines))
    table_rows=[]
    for r in table("walk_moments"):
        s,n,k,j,l,u=map(int,r.values())
        assert n==s*s and u-l==1
        if s in (2,3,4,6,8,12,16,20,24):
            factor=l/(10**12*2**(s+1))
            val=log(factor)/(1-s)
            table_rows.append(" & ".join([str(s),str(n),fmt(k),f"{factor:.7f}",f"{val:.6f}"])+r"\\")
    tex(out,"WalkMoments","\n".join(table_rows))


def phase_chart():
    """Root of collision probabilities, distinguishing actual meetings."""
    rows = [tuple(map(int, r.values())) for r in table("walk_matches")]
    assert rows[-1][0] >= 14
    top = rows[-1][0]
    draw = [r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]

    def y(z):
        return .55+7.65*(z-.2)

    def x(n):
        return 1.15+10.55*(n-2)/(top-2)

    def point(n, z):
        return f"({x(n):.4f},{y(z):.4f})"

    for z in (.2,.3,.4,.5,.6,.7,.8):
        draw.append(r"\draw[Stone!21] "+point(top, z)+"--"+point(2, z)+
                    r" node[left,text=Stone]{"+f"{z:.1f}"+"};")
    for n in range(2, top+1):
        draw.append(r"\node[below,text=Stone] at "+point(n,.2)+" {"+str(n)+"};")
    draw.append(r"\node[text=Stone,anchor=north west] at (12,.60) {Steps \(n\)};")
    for z, label in ((.75785,"Walk test"),(.7002,"Canonical test")):
        draw.append(r"\draw[densely dashed,Stone] "+point(2,z)+"--"+point(top,z)+
                    r" node[right,text=Stone]{"+label+"};")
    same, diff = [], []
    for n,m,s,l,q,a,b,u,peak,g in rows[1:]:
        assert n==m and l==2*3**n and s==l-2**n
        assert 0 < (a << m)+b < 2**(3*n+m)
        same.append(point(n,(a/8**n)**(1/n)))
        diff.append(point(n,(b/2**(3*n+m))**(1/n)))
    for seq,color,label in ((same,"Coral","Same site"),(diff,"Sea","Different sites")):
        draw.append(r"\draw[line width=1.2pt,line join=round,"+color+
                    "] plot coordinates {"+" ".join(seq)+"};")
        draw.extend(r"\fill["+color+"] "+z+" circle (1.6pt);" for z in seq)
        anchor = "north west" if color == "Coral" else "west"
        draw.append(r"\node[anchor="+anchor+",text="+color+"] at "+seq[-1]+
                    r" {\bfseries "+label+"};")
    draw.append(r"\end{tikzpicture}\end{center}")
    return "\n".join(draw)


def reach_rows():
    """Successful key tests and exact interval thresholds from the gap search."""
    keys = {int(r["k"]):int(r["steps"]) for r in table("walk_keys")
            if int(r["failed_inputs"]) == 0}
    for k, total in ((9,64),(10,24)):
        part = list(table("walk_key_parts"+str(k)))
        keys[k] = max(int(r["steps"]) for r in part)
        assert sum(int(r["missing_pairs"]) for r in part
                   if int(r["steps"]) == keys[k]-1) == total
    padded = {3:4,4:7,5:10}
    for k in range(6,11):
        part = [r for r in table("walk_padded") if int(r["k"]) == k]
        padded[k] = max(int(r["steps"]) for r in part)
        assert set(int(r["low"]) for r in part if int(r["failed_inputs"]) == 0) == \
            set(range(0, 1 << (k-3), 8))
        if k == 10:
            assert sum(int(r["missing_pairs"]) for r in part
                       if int(r["steps"]) == padded[k]-1) == 6624
    L = {int(r["j"])+2:int(r["minimum"])+1 for r in table("strong_levels")}
    M = {int(r["j"]):int(r["maximum"]) for name in ("single_levels","single31")
         for r in table(name)}
    counts = {int(r["n"]):int(r["smooth"]) for r in table("complexity")}
    import gzip
    count = 2*L[10]
    with gzip.open(DATA/"strong_hist.csv.gz","rt") as hist:
        for r in DictReader(hist):
            j,s,z=map(int,r.values())
            if j > 8:
                break
            count += max(0,L[10]-s-1)*z
    counts[L[10]] = count
    exact = {}
    for record in table("recurrence"):
        a,b,d,last = (int(record[x]) for x in ("first","last","gap","at_last"))
        assert d+b-1 == last and a == len(exact)+1
        for j in range(a,b+1):
            exact[j] = d+j-1
    assert len(exact)==133
    rows = []
    for k in range(3,11):
        h = k+padded[k]-1
        assert exact[L[k]] <= M[h]-1
        row = k,keys[k],padded[k],L[k],counts[L[k]],exact[L[k]]
        rows.append(" & ".join(map(fmt,row))+r"\\")
    assert row==(10,25,22,133,30266,1104098)
    return "\n".join(rows)


def prescribed_chart():
    """Bounds from an arbitrary prescribed column, in bits per walk step."""
    rows = [tuple(map(int,r.values())) for r in table("walk_dual")
            if int(r["height"]) == 27]
    assert [r[2] for r in rows] == list(range(1,len(rows)+1))
    assert len(rows) >= 24
    grid = 2**28
    draw = [r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    def x(value):
        return 1.85+12.45*(value-.52)/.03

    select = [1,4,8,12,16,20,24,len(rows)]
    select = sorted(set(select))
    for j in range(520,551,5):
        label=f"{j/1000:.3f}"
        draw.append(r"\draw[Stone!22] ("+f"{x(j/1000):.3f},4.31)--({x(j/1000):.3f},0.45)"+
                    r"node[below,text=Stone] {"+label+"};")
    draw.append(r"\draw[Coral,thick,densely dashed] ("+f"{x(.53474):.3f},4.31)--({x(.53474):.3f},0.45);")
    for i, t in enumerate(select):
        m,h,_,l,u,*_ = rows[t-1]
        assert (m,h) == (18,27) and .52 < l/grid < u/grid < .55
        y = 4.12-3.45*i/(len(select)-1)
        a,b = x(l/grid),x(u/grid)
        draw.append(r"\node[anchor=east,text=Stone] at (1.46,"+f"{y:.3f})"+
                    r" {"+str(t)+"};")
        draw.append(r"\draw[Sea,line width=2.5pt] ("+f"{a:.4f},{y:.3f})--({b:.4f},{y:.3f});")
        for endpoint in a,b:
            draw.append(r"\fill[Sea] ("+f"{endpoint:.4f},{y:.3f}) circle (1.7pt);")
    draw.extend([r"\node[anchor=east,text=Stone] at (1.47,4.66) {Round};",
                 r"\node[anchor=west,text=Coral] at (2.05,4.66) {Fair colors, about \(0.53474\)};",
                 r"\node[anchor=east,text=Stone] at (14.4,4.66) {Bits per step};",
                 r"\end{tikzpicture}\end{center}"])
    lo,hi = rows[-1][3:5]
    lower,upper=lo*10**5//grid,(hi*10**5+grid-1)//grid
    return "\n".join(draw), f"{lower/10**5:.5f}", f"{upper/10**5:.5f}"

def plot(out):
    chart,lo,hi = prescribed_chart()
    tex(out,"FixedChart",chart)
    tex(out,"FixedLower",lo)
    tex(out,"FixedUpper",hi)
    high=[]
    for label,n,r in zip((r"2\cdot3^{34}",r"2^{56}",r"10^{17}",r"2\cdot3^{35}"),
                         (2*3**34,2**56,10**17,2*3**35),table("high_samples"),strict=True):
        w,k,c,d=(int(r[z]) for z in ("w_sum","k_sum","w_excess","k_excess"))
        assert int(r["length"])==n and 2*w-3*n==c and 2*k-3*n==d
        assert k==w+1-int(r["window"][0])
        if n==10**17:
            assert k-n==50000000022520652
        high.append(r"\("+label+r"\) & "+" & ".join(map(fmt,(n,c,d)))+r"\\")
    tex(out,"HighRows","\n".join(high))
    tex(out,"PhaseChart",phase_chart())
    tex(out,"ReachRows",reach_rows())
    walk_information(out)
    tex(out,"WalkChart",walk_chart())
    walk=[]
    fib = [1,1]
    for _ in range(41):
        fib.append(sum(fib[-2:]))
    for r in table("walk_words"):
        h,z,_,peak,_,_,u,k,b,c,p,t,q=map(int,r.values())
        assert p<=fib[h] and peak<=2*fib[h]
        assert 0<=t<=k<=u and t*z<=q<=c<=b==2**h
        if h in (4,8,12,18,24,30,36,42):
            walk.append(" & ".join((str(h),fmt(z),fmt(u),f"{100*k/u:.2f}"+r"\%",
                                    f"{100*c/b:.2f}"+r"\%",fmt(p)))+r"\\")
    tex(out,"WalkRows","\n".join(walk))
    bandrows=[]
    bands=list(table("band_counts"))
    for row in bands:
        n,m,h,k,a,b,c,d=map(int,row.values())
        assert m==2*3**n and h==(n+1)//2 and k==n-h+1 and 1<=a/b<=c/d
        if n in (4,8,12,16,18,20,int(bands[-1]["N"])):
            bandrows.append(f"{n}&{fmt(m)}&{h}--{n}&{a/b:.6f}&{c/d:.6f}"+r"\\")
    tex(out,"BandRows","\n".join(bandrows))
    harmrows=[]
    heights=list(table("height_counts"))
    tests=list(table("harmonic_ends"))
    for row in tests:
        h,n,m,a,b,c,d,t,u,r=map(int,row.values())
        assert n==int(heights[h]["words"]) and abs(2*m-2*a-b-c)<=4
        if h in set(range(9,14))|{int(tests[-1]["h"])}:
            harmrows.append(f"{h}&{fmt(n)}&"+rf"\({d/1e12:.3f}\)&\({u/1e12:.3f}\)\\")
    tex(out,"HarmRows","\n".join(harmrows))
    band,endpoint=[],[]
    for v in table("prefix"):
        n=int(v["N"])
        if n==0:
            continue
        high=Fraction(int(v["max_ratio_sum"]),2*int(v["max_ratio_at"]))
        low=Fraction(int(v["min_ratio_sum"]),2*int(v["min_ratio_at"]))
        tail=Fraction(int(v["end_sum"]),2*int(v["end"]))
        assert low<=tail<=high and int(v["end"])==2*3**n
        def point(x):
            return "(%d,%.5f)"%(n,log10(abs(x)))
        band.append(point(max(abs(low),abs(high))))
        if tail:
            endpoint.append(point(tail))
    assert n==33
    tex(out,"BandGraph"," ".join(band))
    tex(out,"EndGraph"," ".join(endpoint))
    number(out,"EndExcess",v["end_sum"])
    number(out,"EndLength",v["end"])


def census(out):
    obs={int(v["N"]):v for v in table("observed")}
    txt=[]
    for v in table("summary"):
        n=int(v["N"])
        if n not in (12,16,20,24,28,30,31,32,33):
            continue
        if n not in obs:
            continue
        r=obs[n]
        a=Fraction(int(r["count_squares"]),4*2**n)
        b=Fraction(int(r["length_squares"])*2**n,2*3**(2*n))
        def dec(x):
            return f"{float(x):.6f}" if x!="" else r"\textemdash"
        txt.append(" & ".join(map(str,(n,v["threshold"],dec(v["aligned_pass"]),
                   v["max_global"],dec(v["global_mean"]),dec(a),dec(b))))+r" \\")
    tex(out,"CensusRows","\n".join(txt))
    v=list(table("global"))[-1]
    assert int(v["N"])==33
    number(out,"Distinct",v["distinct"])
    counts=list(map(int,v["histogram"].split()))
    assert len(counts)==13 and sum(counts)==2*3**33
    tex(out,"Bars"," ".join("(%d,%.6f)"%(i,c/(2*3**33)) for i,c in enumerate(counts[:9])))


def finite(out):
    exc={(int(v["q"]),v["word"]): v for v in table("last_exceptions")}
    radii=[500,5000,8191,10000,16000,25000,30000,32029]
    last=max(n for n,_ in exc)
    if last>radii[-1]:
        radii.append(last)
    lines=[]
    for q in radii:
        row=exc[q,"K"]
        m=int(row["first_safe"])
        d=int(row["excess_below"] if int(row["last_below"])==m-1 else row["excess_above"])
        assert abs(d)*q>m-1
        lines.append(" & ".join(["$1/"+fmt(2*q)+"$",fmt(exc[q,"W"]["first_safe"]),fmt(m),
                                fmt(m-1),"$%+d$"%d])+r" \\")
    tex(out,"ThresholdRows","\n".join(lines))
    number(out,"FinalRadius",2*last)
    number(out,"FinalSafe",exc[last,"K"]["first_safe"])
    lines=[]
    for row in table("coverage"):
        n=int(row["N"])
        if row["word"]=="K" and n in (12,16,20,24,28,30,31,32,33):
            lines.append(" & ".join((str(n),fmt(row["sites"]),fmt(row["first_missing"]),
                         fmt(row["missing_at_first"]),fmt(row["exact_through"])))+r" \\")
    tex(out,"MissingRows","\n".join(lines))
    for row in table("appearance"):
        if int(row["from_length"])<=1_000_000<=int(row["through_length"]):
            number(out,"Million"+row["word"],int(row["last_start"])+1_000_000)


def iterates(out):
    by_t = {int(r["t"]):r for r in table("iterate_extrema") if int(r["n"]) == 2**24}
    assert set(by_t) == set(range(1,26))
    data = []
    for group in ((1,), (2,), (3,), (8,), (9,10,11), tuple(range(12,26))):
        t = group[0]
        m, M = (int(by_t[t][k]) for k in ("first_min","first_max"))
        assert all(int(by_t[j]["first_min"]) == m and int(by_t[j]["first_max"]) == M
                   for j in group)
        label = str(t) if len(group)==1 else f"{t}--{group[-1]}"
        data.append(" & ".join((label,fmt(m),fmt(M)))+r" \\")
    tex(out,"IterateRows","\n".join(data))


def windows(out):
    # Compare all three scores on the same cutoff, retaining the actual
    # count and sign of the particular maximizing word from the replay.
    by_name = {(t["word"], t["score"], t["n"], t["code"], t["seed"]): t
               for t in table("factor_starts")}
    scores = list(table("factor_scores"))
    stop = max(int(t["k"]) for t in scores)
    number(out, "FactorStop", 2**stop)
    rows = []
    for v in scores:
        if int(v["k"]) != stop or v["word"] != "W":
            continue
        key = tuple(v[a] for a in ("word", "score", "n", "code", "seed"))
        w = by_name[key]
        c, signed, n, d = (int(w[a]) for a in ("visits", "signed", "n", "d"))
        assert v["value"] == w["value"] and v["d"] == w["d"]
        z = {"excess": c-n/d, "deficit": n/d-c, "parity": abs(signed)}[v["score"]]/sqrt(1+n/d)
        rows.append(" & ".join((v["score"].title(), f"{z:.5f}", fmt(n), fmt(w["length"]),
                                fmt(d), fmt(c), rf"\({signed:+d}\)"))+r" \\")
    assert len(rows) == 3
    tex(out, "FactorRows", "\n".join(rows))
    points = []
    for v in table("circle_census"):
        h = int(v["h"])
        length = 2*3**h
        sites = int(v["sites"])
        for cap in (1, 2):
            a = int(v["min"+str(cap)])/length
            b = 1 - int(v["loss"+str(cap)])/(length*sites)
            c = int(v["max"+str(cap)])/length
            assert 0 <= a <= b <= c <= 1
            y = (h-1)*1.0 + (0.13 if cap == 2 else -0.13)
            points.append(r"\Interval{%s}{%.2f}{%.8f}{%.8f}{%.8f}"%(
                "Sea" if cap == 1 else "Coral", y, a, b, c))
    number(out, "WindowLast", h)
    number(out, "WindowSize", length)
    number(out, "WindowLeast", v["min1"])
    number(out, "WindowMost", v["max1"])
    tex(out, "Intervals", "\n".join(points))


def lines(out):
    paths = ("fixed", "fit", "shell")
    rows = [r for r in table("line_fits") if r["word"]=="K" and int(r["log2_N"])>=5]
    last = int(rows[-1]["log2_N"])
    assert last>=22
    number(out,"RmsN",1<<last)
    number(out,"RmsPower",last)
    curves = {k: [] for k in paths}
    summary = []
    for r in rows:
        i = int(r["log2_N"])
        row = [str(i),fmt(2**i)]
        for k in paths:
            lo, hi = [int(r[f"rms_{k}_{s}"])/1e8 for s in ("lo", "hi")]
            assert 0<lo<=hi and hi-lo < (1+lo)*1e-5
            val = (lo+hi)/2
            row.append(f"{val:,.2f}".replace(",", r"\,"))
            curves[k].append((i,log10(val)))
        if i in (10,20,30,40,last) and (i==last or i<=last-2):
            summary.append(" & ".join(row)+r" \\")
    tex(out,"RmsRows","\n".join(summary))
    tex(out,"RmsTicks",",".join(map(str,range(5,last+1,5))))
    extreme = 1+int(max(y for v in curves.values() for _,y in v))
    tex(out,"RmsTop",str(extreme))
    tex(out,"RmsMarks",",".join(str(t)+"/"+("0.1" if t<0 else fmt(10**t)) for t in range(-1,extreme+1)))
    tex(out,"RmsX",f"{13.9/(last-5):.6f}")
    tex(out,"RmsY",f"{4.25/(extreme+1):.6f}")
    for k in paths:
        tex(out,"Rms"+k.title()," ".join("(%d,%.6f)"%(i,y) for i,y in curves[k]))
    match = {int(r["t"]): int(r["match"]) for r in table("odd_matches")}
    odd = list(table("odd_circles"))
    end = int(odd[-1]["j"])
    summary = []
    for r in odd:
        j = int(r["j"])
        if j not in (5,10,15,20,end):
            continue
        row = [str(j),fmt(r["length"]),r"\("+fmt(r["excess"])+r"\)",fmt(match[2*j])]
        summary.append(" & ".join(row)+r" \\")
    tex(out,"OddRows","\n".join(summary))
    number(out,"MatchLong",match[88])


def later(out):
    counts = {int(r["height"]):r for r in table("height_counts")}
    records = {int(r["height"]):r for r in table("height_coverage") if r["word"]=="K"}
    rows = []
    for h in (5,10,15,20,25,28,29,30,31):
        c, v = counts[h], records[h]
        rows.append(" & ".join(map(fmt, (h,c["words"],v["prefix"],v["last_words"])))+r" \\")
    tex(out,"Arrivals","\n".join(rows))
    assert int(records[31]["length"])-int(records[31]["last_words"])+1==1210704
    trees = {}
    for s in table("sibling_signs"):
        if int(s["both"])==0:
            a,b,h = int(s["start"]), int(s["sign"]), int(s["height"])
            trees[a,b] = h
    last = max(t for t,_ in trees)
    assert last>=24
    rows = []
    for t in sorted({5,10,15,20,21,22,23,24,last}):
        rows.append(" & ".join(map(fmt,(t,1<<(t-1),trees[t,-1],trees[t,1])))+r" \\")
    tex(out,"SiblingRows","\n".join(rows))



def new_evidence(out):
    h35, = (r for r in table("fixed_summary") if r["mode"]=="final_fixed" and r["h"]=="35")
    assert int(h35["roots"])==1<<34
    assert int(h35["complete_error_xq"])+int(h35["q"])*int(h35["boundary_error_ceil"])<=5338214283
    assert int(h35["refined_hi_x1e15"])<=500017839149238
    assert min(int(r["phase_up_x1e15"]) for r in table("phase_information"))<=4656981
    assert min(int(r["exponent_upper_x1e15"]) for r in table("mesh"))<=2709511292145371
    def fixed(v,upper=False):
        u=(int(v)+(99 if upper else 0))//100
        return f"{u//10000}.{u%10000:04}"
    text=[]
    for r in table("error_entropy"):
        b = int(r["b"])
        if b in (15,18,20,22,23,24,25,26,27):
            text.append(" & ".join((str(b),fmt(r["last"]),fixed(r["W_all_lo"]),fixed(r["K_all_lo"]),
                                    fixed(r["W_half_lo"])+"--"+fixed(r["W_half_hi"],True)))+r" \\")
    tex(out,"BinRows","\n".join(text))
    top = {int(r["j"]):int(r["length"]) for r in table("odd_circles")}
    arr = {int(r["height"]):int(r["prefix"]) for r in table("height_coverage") if r["word"]=="K"}
    seen = {}
    for r in table("tree_incidence"):
        j,h = int(r["j"]),int(r["h"])
        seen[j,h]=tuple(int(r[c]) for c in ("min_count","max_count","keys","seen"))
    rows=[]
    for j in (8,10,12,16,18,20,21,22,23,24):
        a=max(h for i,h in seen if i==j and seen[i,h][0])
        k=max(h for h,p in arr.items() if p<=top[j])
        l,u = seen[j,a][:2]
        _,_,m,n=seen[j,a+1]
        rows.append(" & ".join((str(j),str(a),str(k),fmt(l)+"--"+fmt(u),fmt(m-n)))+r" \\")
    tex(out,"CircleCoverage","\n".join(rows))
    assert top[22]==181424193406557 and seen[22,27][2]-seen[22,27][3]==1864
    live = [r for r in table("initial_chains") if r["h"]=="31" and not int(r["odd_found"])]
    assert len(live)==12 and int(live[0]["p"])==59646101846
    rows=[]
    groups={}
    bars=[]
    for row in table("orientation_maxima"):
        i=int(row["N"])
        if not 1<=i<=25:
            continue
        a=int(row["lower_1e12"])/10**12
        b=int(row["upper_1e12"])/10**12
        assert 0<=a<=b<3
        color="Coral" if i==17 else "Sea"
        bars.append(r"\fill[%s] (%.2f,0) rectangle (%.2f,%.7f);"%(color,i-.33,i+.33,a))
        if b-a>.0001:
            bars.append(r"\draw[Ink,line width=1.1pt] (%d,%.7f)--(%d,%.7f);"%(i,a,i,b))
    assert len(bars)>=25
    tex(out,"OrientationBars","\n".join(bars))
    for r in table("periodic_paths"):
        t=int(r["period"])
        groups.setdefault(t,[]).append(tuple(int(r[c]) for c in ("total","depth","pairs")))
    for t,g in sorted(groups.items()):
        if t>=12:
            N,d,p=g[-1]
            assert not p and g[-2][1]==d-2
            rows.append(" & ".join(map(fmt,(t,N,d-2,g[-2][2],d)))+r" \\")
    tex(out,"PeriodicRows","\n".join(rows))
    rows=[]
    for r in table("spacing_bounds"):
        h=int(r["h"])
        if h in (5,10,15,21,23,24,27,28,30,31,32,33,34,35,36):
            lo = "" if int(r["raw_exact"]) else r"\ge "
            dr = "" if int(r["driver_exact"]) else r"\ge "
            rows.append(" & ".join((str(h),fmt(r["from_length"]),fmt(r["through_length"]),
                                    "$"+dr+fmt(r["driver_min"])+"$","$"+lo+fmt(r["raw_min"])+"$"))+r" \\")
    tex(out,"SpacingRows","\n".join(rows))


def observations(out):
    joint = list(table("joint_stops"))
    N = max(int(r["N"]) for r in joint)
    k = N//2
    limit = int(Fraction(4547,4000)**k)
    number(out,"JointDepth",N)
    number(out,"JointHalf",k)
    number(out,"JointLimit",limit)
    number(out,"JointTotal",2*3**N)
    rows = []
    for name in ("U","C","V"):
        items = [(int(r["global"]),int(r["local"]),int(r["sites"])) for r in joint
                 if int(r["N"])==N and r["rule"]==name]
        assert sum(z for g,m,z in items) == 2*3**N
        counts = [sum(z for g,m,z in items if m<=limit),
                  sum(z for g,m,z in items if g==1 and m<=limit),
                  sum(z for g,m,z in items if g==m==1)]
        assert counts[0] >= counts[1] >= counts[2] > 0
        rows.append(" & ".join(("$"+name+"$",*map(fmt,counts)))+r" \\")
    tex(out,"JointRows","\n".join(rows))
    checks = {int(r["depth"]):r for r in table("split_information") if r["score"]=="1"}
    rows = []
    for n in range(max(checks)-4,max(checks)+1):
        r = checks[n]
        x = int(r["per_site_floor_x1e15"])
        y = int(r["poisson_floor_x1e15"])
        s = r"$\le$" if x<y else r"$\ge$"
        rows.append(" & ".join((str(n),fmt(r["sites"]),f"{x/1e15:.9f}",
                                s,fmt(r["exponent10"])))+r" \\")
    tex(out,"InfoRows","\n".join(rows))
    assert int(checks[28]["exponent10"]) >= 22852
    last = next(r for r in table("skew_balance") if r["N"]=="35" and r["height"]=="31")
    assert [int(last[c]) for c in ("D","edge_correction","V","G")] == [
        34360831976,7,34359954438,103080740838]
    assert int(last["T"]) == 51539616594


def histogram(out):
    gain={int(r["N"]):r for r in table("forecast")
          if int(r["N"])-int(r["height"])==4}
    tv={int(r["N"]):r for r in table("phase_poisson") if r["mean"]=="8"}
    rows=[]
    for n in sorted({12,16,20,24,28,max(gain)}|({32} if max(gain)>=32 else set())):
        h=n-4
        digit,repeat=[int(gain[n][k])/10**9/(1<<h) for k in ("digit_gain","repeat_gain")]
        d=int(tv[n]["joint"])/10**12
        rows.append(f"{n} & {h} & {digit:.6f} & {repeat:.6f} & {d:.6f}"+r" \\")
    tex(out,"ForecastRows","\n".join(rows))


def periods(out):
    from make_periods import chart
    tex(out,"PeriodChart",chart())
    # At h=50 the two h=49 survivors have already been checked.
    old=[r for r in table("phase_front") if 46<=int(r["h"])<=50]
    lines=[]
    for r in old:
        h=int(r["h"])
        assert int(r["count"])>=1<<27 or h==50
        assert h<50 or int(r["pairs"])==2
        lines.append(" & ".join(fmt(r[k]) for k in ("h","pairs","split","v","p"))+r" \\")
    assert len(lines)==5
    tex(out,"PhaseRows","\n".join(lines))
    lines=[]
    limit=int(next(table("repeat_limit"))["limit"])
    assert limit>=38034907565647191
    for kind,label in [("equal","Equal"),("odd","Equal at odd shift"),("complement","Complementary")]:
        rec=[r for r in table("higher_collisions") if r["word"]=="W" and r["kind"]==kind
             and int(r["second"])+int(r["first"])<=38034907565647191][-1]
        assert int(rec["last"])+int(rec["second"])<=38034907565647191
        lines.append(" & ".join([label,fmt(rec["last"]),fmt(rec["second"])])+r" \\")
    tex(out,"LongRows","\n".join(lines))
    assert sum(int(r["length"]) for r in table("long_pair_checks")
               if int(r["second"])+int(r["length"])<=38034907565647191)==11180752746


def measurements(out):
    def lines(name,body):
        tex(out,name,"\n".join(" & ".join(map(str,v))+r" \\" for v in body))
    caps=list(table("capped_words"))
    height=max(int(r["N"]) for r in caps)
    t=2*3**height
    assert height>=27
    tex(out,"CapDepth",str(height))
    tex(out,"CapSize",fmt(t))
    a=[]
    for r in caps:
        if int(r["N"])!=height:
            continue
        assert int(r["sites"])==t
        a.append([r["scale"],fmt(r["n"]),f"{int(r['pairs'])/t:.5f}",
                  f"{int(r['distinct'])/t:.6f}",f"{int(r['unique'])/t:.6f}",r["peak"]])
    assert len(a)==6
    lines("CapRows",a)
    a=[]
    for r in table("stopped_energy"):
        n=int(r["N"])
        if n not in (5,10,14,17,18,19,20,21,22):
            continue
        t=int(r["sites"])
        e=int(r["energy"])
        a.append([n,fmt(t),fmt(e),f"{e/(n*n*t):.5f}",f"{e/int(r['independent']):.5f}"])
    lines("PairEnergyRows",a)
    a=[]
    from math import comb
    for row,p in zip(table("parity_scores"),table("parity_products"),strict=True):
        n=int(row["N"])
        if int(row["digit"]) or n not in (12,16,20,24,27,28,29,30,31,32):
            continue
        assert p["digit"]=="0" and p["N"]==row["N"]
        t=1<<n
        a.append([n,f"{int(row['zero'])/t:.6f}",f"{int(row['two'])/(t*comb(n,2)):.8f}",
                  f"{int(row['neighbor_energy'])/int(row['neighbor_den']):.7f}",
                  f"{int(p['triple_excess'])/int(p['denominator']):.8f}"])
    lines("ParityScoreRows",a)
    a=[]
    for r in table("adaptive_summary"):
        if r["word"]!="W" or int(r["N"]) not in (8,12,16,19,20,21,22,23,24):
            continue
        t=int(r["sites"])
        a.append([r["N"]]+[f"{int(r[f])/t:.5f}" for f in ("fixed2","move_d2","move_k2","both2","small2")])
    lines("AdaptRows",a)
    a=[]
    hits={(r["h"],r["n"]):r for r in table("marked_first")}
    for r in table("marked_mass"):
        if r["n"]!="1000000":
            continue
        h=int(r["h"])
        v=int(r["words"])
        assert v==912143297883050+(1<<(33-h))*(3**h-2**h)
        if h in (1,4,7,10,12,13,14):
            cap=int(hits[r["h"],r["n"]]["prefix_K"])
            a.append([h,fmt(v),fmt(v-912143297883050),fmt(cap-31518785096253057)])
    lines("MarkedOverview",a)
    a=[]
    for r in table("third_ranges"):
        q=Fraction(r["fraction"])
        if q in (Fraction(41,100),Fraction(135102,394987)):
            continue
        a.append([r"\("+str(q)+r"\)",r"\(10^{"+r["exponent"]+r"}\)",r["count"],fmt(r["last"]),fmt(r["match"])])
    lines("ThirdRows",a)
    a=[]
    for r in table("triple1536_limits"):
        if int(r["k"]) not in (47,50,55,60,100,150,165,226):
            continue
        a.append([r["k"],r"\(10^{"+r["exponent"]+r"}\)",fmt(r["spans"]),fmt(r["last_n"]),fmt(r["span"])])
    lines("TripleRows",a)
    big={int(v["N"]):v for v in table("capped_words") if v["scale"]=="6"}
    a=[]
    for v in table("block_stops"):
        n,k,d,b,p,u=[int(v[tag]) for tag in ("N","h","sites","blocks","pairs","distinct")]
        if k!=n//3:
            continue
        w=big[n]
        a.append([str(n),str(k),f"{int(w['pairs'])/d:.6f}",f"{p/d:.6f}",f"{u/d:.6f}",
                  w["peak"],str(len(v["site_histogram"].split()))])
    lines("TwoCountRows",a[-6:])
    number(out,"TwoStarts",d)
    a=[]
    for v in table("two_samples"):
        n,k,d,g,r,c,f,t=[int(v[tag]) for tag in ("N","k","sites","G_num","R_num","C_num","F_num","peak_num")]
        a.append([str(n),str(k),f"{g/d:.6f}",f"{r/(d*10**9):.6f}",f"{c/(d*k*10**9):.6f}",
                  f"{f/(d*k*10**9):.6f}",f"{t/(k*10**9):.0f}"])
    lines("TwoTileRows",a[-6:])
    a=[]
    for v in table("plain_tests"):
        n,h,l,d,b,L,m,p,u,s,z=map(int,v.values())
        assert (d+b-1)//b>=l
        a.append([str(n),fmt(b),fmt(l),str(L),f"{p/d:.6f}",f"{s/d:.6f}",str(u),str(z)])
    lines("PlainRows",a[-6:])
    number(out,"PlainStarts",d)
    group={}
    for v in table("relative_lengths"):
        r={k:int(z) for k,z in v.items()}
        group.setdefault(r["N"],[]).append(r)
    a=[]
    for n,rows in group.items():
        m=rows[0]["sites"]
        assert [r["h"] for r in rows]==list(range(n,0,-1))
        assert all(r["sites"]==m for r in rows)
        mean=Fraction(sum(r["tiles"]*r["sum_squares"] for r in rows),n*m*m)
        maximum=max(Fraction(r["tiles"]*r["maximum"],m) for r in rows)
        over=Fraction(sum(r["over_two"] for r in rows),n*m)
        if n in (10,16,20,24) or n>max(group)-3:
            a.append([str(n),fmt(m),f"{float(mean):.6f}",f"{float(maximum):.6f}",
                      f"{float(100*over):.5f}"+r"\%"])
    lines("RelativeRows",a)
    number(out,"RelativePairs",n*m)
    number(out,"RelativeTail",sum(r["over_two"] for r in rows))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    a.directory.mkdir(parents=True,exist_ok=True)
    with (a.directory/"report-data.tex").open("w") as out:
        plot(out)
        census(out)
        finite(out)
        iterates(out)
        windows(out)
        lines(out)
        later(out)
        new_evidence(out)
        observations(out)
        histogram(out)
        periods(out)
        measurements(out)


if __name__=="__main__":
    main()
