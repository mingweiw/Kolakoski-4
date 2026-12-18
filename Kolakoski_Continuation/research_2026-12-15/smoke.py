#!/usr/bin/env python3
"""Replay a cross-section of the enumerations in a fresh temporary directory."""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"


def subset(name, select=lambda *args: True):
    with (DATA / (name+".csv")).open() as f:
        return [next(f).rstrip()] + [r.rstrip() for r in f if select(*r.rstrip().split(","))]


def through(n):
    return lambda h, *_: int(h) <= n


def only(n):
    return lambda h, *_: int(h) == n


def match(tag, got, want):
    if isinstance(got, Path):
        got = got.read_text().splitlines()
    if got != want:
        for j, (a, b) in enumerate(zip(got, want)):
            if a != b:
                raise AssertionError((tag, j, a, b))
        raise AssertionError((tag, len(got), len(want)))
    print(f"{tag} agreed on {len(want)-1} rows", flush=True)


def word_tests(run, tmp):
    """Replay boundary handling, sparse first hits and the two driver streams."""
    def compressed(name, index):
        with gzip.open(DATA / (name+".csv.gz"), "rt") as records:
            header = next(records).rstrip()
            lines = []
            for row in records:
                key = int(row.split(",", 1)[0])
                if key > index:
                    break
                if key == index:
                    lines.append(row.rstrip())
        assert lines
        return [header] + lines

    def trim(records):
        return [row.split(",", 1)[1] for row in records]

    for n, h in ((5, 5), (15, 13)):
        path = tmp/str(n)
        run("long_scan", n, n-1, tmp, "own")
        stop = int(subset("global", only(n))[1].split(",")[2])+1
        target = subset("coverage_scans", only(n))
        gaps = compressed("missing", n)
        edges = trim(subset("coverage_edges", only(n)))
        assert len(edges) == 12
        for table, flags in (("own", []), ("cuts17", ["--project", stop])):
            args = (n, h, table, "missing", "edges", *flags)
            match("ordinary coverage", run("coverage", *args), target)
            match("missing classes", tmp/"missing", trim(gaps))
            match("edge keys", tmp/"edges", edges)
            match("counted coverage", run("coverage", *args, "--counts", table+".bin"), target)
            match("missing classes with counts", tmp/"missing", trim(gaps))
            match("edge keys with counts", tmp/"edges", edges)
        assert (tmp/"own.bin").read_bytes() == (tmp/"cuts17.bin").read_bytes()
        run("verify_ranges", 6, stdin="\n".join(gaps)+"\n")
        _, _, _, _, cap, threshold, *_ = subset("coverage", only(n))[1].split(",")
        flags = []
        if n == 15:
            (tmp/"threshold").write_text(f"{h} {threshold}\n")
            flags = ["threshold", "short"]
        values = run("prefix_law", n, h, cap, "own.bin", "edges", path.with_suffix(".levels"),
                     *flags, path.with_suffix(".pairs"))
        path.with_suffix(".law").write_text("\n".join(values)+"\n")
        for script in ("window_law", "window_pairs", "sharp_windows"):
            args = ["--direct"] if n == 5 else []
            if args and script != "sharp_windows":
                args.append(cap)
            subprocess.run([sys.executable, "-B", HERE/(script+".py"), "--raw", tmp, "--N", str(n),
                            *args], check=True)

    # The h=13 first-hit experiment includes missing classes as well as
    # those whose minimum length is strictly below the first gap.
    combined = (tmp/"missing").read_text().splitlines() + (tmp/"short").read_text().splitlines()[1:]
    all_codes = [row.split(",") for row in compressed("appearance_codes", 13)]
    match("needed classes", combined, [",".join(row[:6]) for row in all_codes])
    (tmp/"need").write_text("\n".join(combined)+"\n")
    replay = [gaps[0]] + ["15,"+s for s in combined[1:]]
    actual = run("verify_ranges", 7, "--offsets", stdin="\n".join(replay)+"\n")
    match("four endpoints and margins", actual, [",".join(r[:3]+r[-2:]) for r in all_codes])
    third = edges[3].split(",")
    assert third[0] == "2"
    run("first_after", 13, 3, int(third[1])+int(third[3]), "need", 128 << 13, "hits", "checks")
    match("first hits", tmp/"hits", trim(compressed("first_hits", 13)))
    run("first_replay", 13, "hits", "checks", "row", "repeats")
    subprocess.run([sys.executable, "-B", HERE/"verify_lags.py",
                    "--raw", tmp/"repeats.lag", "--sample", "--literal"], check=True)
    run("dyadic", 13, "separate", "separate.hist")
    match("marginal phase counts", tmp/"separate.hist", compressed("phase_histogram", 17))
    for source in ("row", "separate"):
        match("dyadic counts", tmp/source, subset("dyadic", only(17)))
    match("prefix returns", tmp/"repeats.prefix", subset("repeat_hits", only(13)))
    match("suffix returns", tmp/"repeats.suffix", subset("suffix_hits", only(13)))
    match("critical left extensions", tmp/"repeats.frontier", subset("frontier_hits", only(13)))
    visits = compressed("near_visits", 13)
    match("early return candidates", tmp/"repeats.nearby", visits)
    stop = int(visits[-1].split(",")[2])
    match("direct early returns", run("raw_early", 13, 1024, "--next", stop), visits)
    first = (tmp/"repeats").read_text().splitlines()[1].split(",")
    answer = subset("prefix_repeats", only(13))[1].split(",")
    assert first[:4] == [answer[0], *answer[3:]]
    assert first[4] == subset("appearance_summary", only(13))[1].split(",")[5]


def change_and_circle_tests(run,tmp):
    """Changes, shortest tours, circle keys and the wide phase representation."""
    strong=(DATA/"strong_levels.csv").read_text()
    for mode in ([9],["--raw",4]):
        match("all adjacent changes",run("bulk_counts",*mode,*range(1,301),stdin=strong),
              subset("bulk_changes",through(300)))
    match("four minimum lengths",run("cover_tours",52,"tours.txt"),
          subset("cover_tours",through(52)))
    match("weighted tree",run("cover_tree",52,*range(1,53)),subset("cover_tree",through(52)))
    sample="\n".join((tmp/"tours.txt").read_text().splitlines()[-7:])+"\n"
    cert=run("cover_tree",52,"--check",stdin=sample)
    assert cert[0]=="n,words,variant,sites,covered,extra_starts"
    rows=[list(map(int,x.split(","))) for x in cert[1:]]
    n,p,_,*sizes=map(int,subset("cover_tours",only(52))[1].split(","))
    assert [r[:5] for r in rows]==[[n,p,i,k,p] for i,k in enumerate(sizes)]
    assert rows[1][5]==rows[3][5]==0
    match("cost thresholds",run("cover_plateau",14,stdin=strong),
          subset("cover_plateau",through(14)))
    ask="height,key\n"+"".join(f"9,{k}\n" for k in range(1<<10))
    direct=run("circle_targets",9,4,stdin=ask)
    assert len(direct)==1025
    match("reverse circular phases",run("circle_targets",9,4,"reverse",stdin=ask),direct)
    ix=DATA/"word_index.bin"
    long_ix=DATA/"word_index_long.bin"
    ask="j,height,key\n"+"".join(f"9,9,{k}\n" for k in range(1<<10))
    hits=run("first_supplement",ix,9,60001,stdin=ask)
    assert len(hits)==1025
    match("supplementary cuts",run("first_supplement",ix,9,60001,"reverse",stdin=ask),hits)
    h=14
    sites=2*3**(h+2)
    ref=run("two_prefixes",ix,h,sites)
    assert len(ref)>1
    for mode in ([],["reverse"]):
        match("wide phase mask",run("cover32",ix,long_ix,h,*mode),ref)
    rows=run("range_sets",h,sites,stdin="\n".join(ref)+"\n")
    gaps=[f"{h+2},{h},"+",".join(r[:2]+r[3:]) for r in (x.split(",") for x in rows[1:])]
    with gzip.open(DATA/"missing.csv.gz","rt") as stream:
        next(stream)
        wanted=[]
        for line in stream:
            n,t=map(int,line.split(",",2)[:2])
            if n>h+2:break
            if n==h+2 and t==h:wanted.append(line.strip())
    assert wanted
    match("wide gap rectangles",[""]+sorted(gaps),[""]+sorted(wanted))


def test(bin_dir, tmp, avx):
    env = {**os.environ, "OMP_NUM_THREADS": "2", "OMP_DYNAMIC": "FALSE"}
    def run(prog, *args, stdin=None):
        cmd = [str(bin_dir / prog), *map(str, args)]
        child = subprocess.run(cmd, cwd=tmp, env=env, capture_output=True,
                               text=True, input=stdin)
        if child.returncode:
            print(child.stderr, file=sys.stderr)
            child.check_returncode()
        return child.stdout.splitlines()

    # Check exact digit output and orientation order without checkpoints.
    from verify_observations import word_and_integral
    from verify_returns import expand
    w = bytes(word_and_integral(360000)[0]).translate(bytes.maketrans(b"\1\2", b"12"))
    from early_cuts import Sums
    from verify_complements import QUERIES
    literal = Sums()
    literal.generate(360000)
    for h in (8,9):
        rec=["height,ordinal,position,phase"]
        for i in range(0,6001,37):
            k,u=literal.key(i,h)
            rec.append(f"{h},{i},{u},{k & ~1}")
        (tmp/f"scale{h}").write_text("\n".join(rec)+"\n")
    from verify_index import pack
    index=tmp/"testindex"
    index.write_bytes(pack(tmp/"scale8",111))
    asks={}
    for i in (0,1,100,2500,5993,5994):
        x=literal.cascade(i,8)
        asks[f"cut {i}"]=str(x)
        for j in range(9):
            k,y=literal.key(i,j)
            asks[f"image {i} {j}"]=f"{y} {k&~1}"
        if i<3500:
            asks[f"sum {x}"]=str(literal(x))
            asks[f"digits {x} 500"]=w[x:x+500].decode()
    for i in range(15,90000,587):
        asks[f"sum {i}"]=str(literal(i))
        asks[f"digits {i} 90"]=w[i:i+90].decode()
    for d in (4,10):
        match("one directory",run("word_index","--data",index,"--depth",d,"batch",
                                  stdin="\n".join(asks)+"\n"),list(asks.values()))
    far = "sum 36028797018963968\ndigits 70845651614717413 64\n"
    assert run("word_index","--data",DATA/"word_index_long.bin","--depth",22,
               "batch",stdin=far) == [
        "54043195539547984",
        "1121122121121122122121121221121122122121122122112122122112112122"]
    tail = "bounds\nsum 106268517595804416\ndigits 159402716181288241 64\n"
    assert run("word_index","--data",DATA/"word_index_four.bin","--depth",22,
               "batch",stdin=tail) == [
        "digits 159402716181288305","sum 106268517595804416","159402776417966067",
        "1212212112112212112122112112122121122122112122122112112122121122"]
    # First-occurrence filtering on a full checkpoint interval. Include
    # overlapping requests, both seed conventions and a partial last lane.
    tiny=Sums()
    desired=[]
    qfile=tmp/"first.csv"
    with qfile.open("w") as q:
        print("h,height,phase,seed,left", file=q)
        for j,(p,h,both) in enumerate(((4,19,False),(7,21,True),(7,21,False),
                                       (11,20,False),(16,19,True)),1):
            k,_=tiny.key(p,h)
            seed=0 if both else (k&1)+1
            print(1,h,k&~1,seed,0,sep=",",file=q)
            for t in range(p+1):
                z,_=tiny.key(t,h)
                if z&~1!=k&~1 or (seed and 1+(z&1)!=seed):
                    continue
                phase,y=tiny.key(t,31)
                desired.append((t,j,y,1+(z&1),phase&~1))
                if t>=3:
                    break
    wanted=["target,ordinal,image,digit,phase"]+[
        f"{j},{t},{y},{b},{phase}" for t,j,y,b,phase in sorted(desired)]
    for cutoff in (17,131073):
        match("first projected matches",run("span_scan",DATA/"word_index.bin",
              qfile,19,cutoff,18,"first"),wanted)
    from verify_iterate_extrema import literal as literal_iterates, raw_csv
    match("repeated cut records",run("iterate_extrema",10,11,64),
          raw_csv(literal_iterates(10,1<<11)))
    match("repeated cut phase hints",run("iterate_extrema",14,18,64,DATA/"word_index.bin"),
          run("iterate_extrema",14,18,256))
    match("spacing",run("initial_spacing", 128, 17, 36, 17, 3),
          subset("initial_spacing", through(128)))
    for blocks in (0,2):
        match("spacing rectangles", run("spacing_boxes",512,13,6,blocks,"fits.csv"),
              subset("spacing_boxes",through(512)))
        match("high spacing hits",tmp/"fits.csv",subset("spacing_hits",through(512)))
    assert run("spacing_replay",17,"fits.csv")==["2 reversed drivers verified"]
    hits = subset("span_hits",lambda t,*_: 1<=int(t)<=7)
    expected = [hits[0]]
    for line in hits[1:]:
        t,p,_,a,b = map(int,line.split(","))
        k,u = literal.key(p,10)
        assert (k&1)+1==a and k&~1==b&2046
        expected.append(f"{t},{p},{u},{a},{k&~1}")
    match("early minimum spans",run("span_scan","early",DATA/"spacing_targets.csv",
                                   8,100000,10),expected)
    from verify_distance import lower as spacing_lower, inputs as spacing_inputs
    assert spacing_lower(756,27,spacing_inputs())==36299627
    short = run("spacing_distance", 32, 8, 10, 5, 8)
    for x,y in zip(short[1:],subset("spacing_distance", through(10))[1:],strict=True):
        assert x.split(",")[3:]==y.split(",")[3:]
    print("Short physical spacing minima passed",flush=True)
    target = subset("line_sums", lambda a,b,*_: int(b) <= 2**20)
    for depth in (1, 12, 16):
        match("line moments", run("line_sums", depth, 20, 10), target)
    match("line phase hints", run("line_sums", 10, 20, 10, DATA/"word_index.bin"), target)
    for extra in ([], ["reverse"]):
        match("error bin sweeps", run("error_bins", 12, "error_hist", *extra),
              subset("error_bins", through(12)))
        match("weighted histograms", tmp/"error_hist", subset("error_hist", through(12)))
    for depth in (5, 10):
        match("sibling signs", run("sibling_signs", 1, 10, depth, 25),
              subset("sibling_signs", through(10)))
    replay = run("sibling_replay", 8, stdin="\n".join(subset("sibling_signs", through(14)))+"\n")
    assert replay == ["78 maximal keys and their reversals, 262 paired signs, "
                      "8 final two-branch eliminations, through height 22."]
    for period in (5, 8):
        scans = run("periodic_paths", period, period, 31, 10, 2, "check")
        match("periodic paths", scans, subset("periodic_paths", only(period)))
        seen = run("periodic_replay", 9, stdin="\n".join(scans)+"\n")
        assert seen == [f"{2*(len(scans)-2)} extremal periodic path prefixes verified. "
                        "1 completed searches."]
    points=set()
    for start,ratio in ((1,2),(2,3)):
        while start<=100000:
            x=start
            while x<=100000:
                points.add(x)
                x=literal(x)
            start*=ratio
    got=run("sum_queries",5,6,"--powers",100000,tmp/"scale8",tmp/"scale9")
    assert got[0]=="x,Sx,h,t,start,image,phase"
    match("adaptive prefix sums",[",".join(x.split(",")[:2]) for x in got],
          ["x,Sx"]+[f"{x},{literal(x)}" for x in sorted(points)])
    seeds=[(3,1,8),(3,-1,13),(12,0,28),(9,1,18),(1,-1,6)]
    points=set()
    for a,d,n in seeds:
        for _ in range(n):
            if a>100000:
                break
            points.add(a)
            a=literal(a)+d
    track="x,shift,steps\n"+"".join(f"{x},{s},{k}\n" for x,s,k in seeds)
    got=run("sum_queries",5,6,"--trajectories",100000,tmp/"scale8",tmp/"scale9",stdin=track)
    match("shifted sums",[",".join(x.split(",")[:2]) for x in got],
          ["x,Sx"]+[f"{x},{literal(x)}" for x in sorted(points)])
    from verify_split import literal as direct_split
    targets=direct_split(2048)
    for h in (1,14,26):
        match("paired colors",run("pair_starts",2048,h//2,13),targets["pairs"])
        match("split exits",run("split_search",2048,h,13),targets["exits"])
        match("integer splits",run("split_integers",2048,h,13),targets["integers"])
    match("small Perron candidates", run("perron"), subset("perron_candidates"))
    match("identity prefix scan",run("prefix_motion",10,13),
          subset("prefix_motion",lambda w,k,*_:int(k)<=13))
    match("quarter movement",run("prefix_motion",11,14,"--quarter"),
          run("prefix_motion",9,14,"--literal","--quarter"))
    questions="".join(f"{letter} {k}\n" for letter in "WK"
                      for k in [1,2,7,1234,65122,100000])
    full=run("motion_follow",10,10,"--literal",stdin=questions)
    match("movement at ten",run("motion_follow",13,10,stdin=questions),full)
    match("movement at nine",run("motion_follow",9,9,stdin=questions),
          [r.rsplit(",",1)[0] for r in full])
    for depth in (5, 9, 11):
        rank_rows = [QUERIES]
        required = ["x,Sx"]
        for t in (0, 127, 610, 3111, 7011):
            phase, image = literal.key(t, 10)
            start = literal.cascade(t, 9)
            for x in (start, start+1, start+22, start+333):
                rank_rows.append(f"{x},9,{t},{start},{image},{phase & ~1}")
                required.append(f"{x},{literal.cascade(x,1)}")
        match("prefix sums", run("sum_queries", depth, 6, stdin="\n".join(rank_rows)+"\n"),
              required)
        from lag_cuts import QUERY, CUTS
        question, solution = [QUERY], [CUTS]
        for t in (0, 967, 2111, 17051):
            phase, image = literal.key(t, 11)
            for n in (t, t+1, t+127, t+543):
                k, v = literal.key(n, 11)
                question.append(f"{n},11,{t},{image},{phase & ~1}")
                solution.append(f"{n},11,{v},{k}")
        match("cut sums", run("sum_queries", depth, 6, "--cuts", stdin="\n".join(question)+"\n"),
              solution)
    from verify_billion import POINTS
    for start, step in ((17409, 129), (20800, 80), (27123, 297)):
        target, stop = start+3379, literal(start)
        checkpoints = [POINTS]
        for t in [*range(0, stop+1, step), stop+121]:
            k, x = literal.key(t, 7)
            checkpoints.append(f"7,{t},{x},{k & ~1}")
        anchors = [CUTS]
        boundary = [start, target, stop]
        for t in boundary:
            k, x = literal.key(t, 7)
            anchors.append(f"{t},7,{x},{k}")
        (tmp/"shortcuts").write_text("\n".join(checkpoints)+"\n")
        (tmp/"anchors").write_text("\n".join(anchors)+"\n")
        expected = ["pass,source,previous,ordinal,position,phase"]
        for j in range(1, 4):
            for t in boundary:
                v, x = literal.key(t, 7)
                k, u = literal.key(literal(t), 7)
                expected.append(f"{j},{t},{x},{literal(t)},{u},{k & ~1}")
            boundary = list(map(literal, boundary))
        match("extended cuts", run("extend_cuts", 7, "shortcuts", "anchors",
                                   start, target, stop, 3, "extend"), expected)
        for j in range(1, 4):
            with (tmp/f"extend{j}.csv").open() as saved:
                assert next(saved).strip() == POINTS
                for line in saved:
                    h, t, x, p = map(int, line.split(","))
                    k, u = literal.key(t, h)
                    assert h == 7 and x == u and p == k & ~1
        from long_index import cuts as lifted_cuts
        run("lift_lanes",7,5,"extend1.csv","new2.bin","new3.bin")
        for j in (2,3):
            with (tmp/f"extend{j}.csv").open() as saved:
                assert next(saved).strip()==POINTS
                target=[tuple(map(int,row.split(",")[1:])) for row in saved]
            assert list(lifted_cuts(tmp/f"new{j}.bin"))==target
    for h in (16, 18, 20):
        for start in (0, 115873, 310000):
            assert run("window_stream", "cut", h, 0, 0, (2<<h)-2, start, start+30000) == [
                w[start:start+30000].decode()]
    for h in (1, 3, 10, 16, 22):
        phase = (0x52ace7a1 & ((1<<h)-1))<<1
        left, right = (), ()
        for i in range(1, h+1):
            c = 1+((phase>>i)&1)
            a = c if len(left)%2 == 0 else 3-c
            b = c if len(right)%2 == 0 else 3-c
            left = (3-a,)+expand(left, (a,))[0]
            right = expand(right, (c,))[0]+(b,)
        assert run("window_stream", "gap", h, phase) == ["".join(map(str, left+right))]
    for h in range(2, 11):
        match("global", run("global", h, f"all{h}"), subset("global", only(h)))
    match("joint_stops", run("joint_stops", 2, 13), subset("joint_stops", through(13)))
    match("capped strings", run("capped_words", 0, 13), subset("capped_hist", through(13)))
    match("two samples",run("two_samples",3,10),subset("two_samples",through(10)))
    for h in range(1,6):
        last=min(13,3*h+2)
        match("aligned forward counts",run("block_stops",h,last),
              subset("block_stops",lambda n,i,*_: int(n)<=last and int(i)==h))
        match("aligned ordinary counts",run("plain_blocks",h,last,1),
              subset("plain_blocks",lambda n,i,*_: int(n)<=last and int(i)==h))
    by_block=run("stopped_pairs",8)
    match("matching labels in aligned blocks",sorted(by_block),sorted(subset("stopped_pairs",through(8))))
    match("prefix-only labels",run("visible_pairs",8),subset("visible_pairs",through(8)))
    match("parity extrema", run("parity_extrema", DATA/"word_index.bin", 17, 11, 9),
          subset("parity_extrema", only(17)))
    match("parity spectrum", run("parity_spectrum", 2, 13), subset("parity_spectrum", through(13)))
    match("split Walsh transform",run("split_spectrum",DATA/"word_index.bin",16,13,12),
          subset("parity_spectrum",only(16)))
    for d in (7,13):
        match("stopping_counts", run("stopping_counts", 0, 13, d),
              subset("stopping_counts", through(13)))
    match("cut_profile", run("cut_profile", "all", 10), subset("cut_profile", through(10)))
    for cutoff in (4, 10):
        match("observed", run("observed", "all", 2, 10, cutoff), subset("observed", through(10)))
    match("aligned", run("aligned", 10), subset("aligned", only(10)))
    for letter in ("W","K"):
        ref = subset("adaptive", lambda w,n,*_: w == letter and n == "12")
        for width in (1459,4096):
            match("adaptive windows "+letter,ref[:1]+run("adaptive_scan",12,letter,width),ref)
    match("harmonic", run("harmonic", 12),
          subset("harmonic", lambda word, N, *_: int(N) <= 12))
    match("small height groups",run("harmonic_groups",12,12,3),
          subset("harmonic",lambda word,N,h,*_: 10<=int(N)<=12 and int(h)<=3))
    match("period maxima",run("period_lengths",256),subset("period_lengths",through(256)))
    assert run("period_lengths",180,58)==(DATA/"exception180.txt").read_text().splitlines()
    from verify_thirds import reduced,as_text
    r=(DATA/"third_roots.txt").read_bytes()
    assert run("period_lengths",256,"--thirds")==r.decode().splitlines()
    rr=as_text(reduced(r)).decode()
    for depth in (5,11):
        match("two lifted cuts",run("guarded",13,depth,stdin=rr),
              subset("third_states",through(13)))
    from verify_squares import layers,digits
    for layer in layers(12):
        pass
    inp="".join(digits(v)+"\n" for v in layer)
    match("short expansion bounds",run("small_cuts",7,12,stdin=inp),
          subset("small_cuts",lambda h,n,*_: int(h)<=7 and int(n)<=12))
    exams=[list(map(int,r.split(","))) for r in subset("period_hits",through(55))[1:]]
    inp="".join(" ".join(map(str,r[3:7]))+"\n" for r in exams)
    assert run("first_codes",1<<20,stdin=inp)==[" ".join(map(str,r[7:])) for r in exams]
    sample = gzip.decompress((DATA/"circle300.txt.gz").read_bytes()).decode().splitlines()
    assert run("circle_census", "--digits", 11) == sample
    for h, d, b in ((3, 5, 24), (4, 6, 37), (5, 8, 87)):
        target = subset("circle_census", only(h))
        match("all smooth windows", run("circle_census", h, d, b), target)
        # The alternative tour need not choose the same extremizers.
        def scores(rows):
            return [[v for i, v in enumerate(r.split(",")) if i < 9 or i % 3 == 0] for r in rows]
        match("opposite tour", scores(run("circle_census", h, d, b, "--other")), scores(target))
    match("positive returns", run("positive_traces", 10, 8), subset("positive_traces", only(10)))
    match("folded returns",run("positive_pairs",10,8),subset("positive_traces",only(10)))
    for m in (2, 4, 9):
        target = subset("odd_circles", through(12))
        match("paired odd circles", run("odd_circles", m, 12), target)
        if avx:
            match("gather odd circles", run("odd_gather", m, 12, "gather"), target)
    match("ordinary integral sums", run("odd_circles", "direct", 12, 13), target)
    match("rotation trees", run("rotation_trees", 7), subset("rotation_trees", through(7)))
    match("rotation sets", run("rotation_replay", 7), subset("rotation_replay", through(7)))
    for j in (0, 4, 9, 11):
        ref = subset("tree_incidence", only(j))
        r = (len(ref)-2)//2
        want = [ref[0]] + ref[:0:-1]
        for extra in ([], ["serial"], ["fold"]):
            match("circular key counts", run("tree_incidence", j, r, *extra), want)
        if j:
            low=max(2,2*r-2)
            missing=[]
            for extra in ([],["fold"]):
                match("reversed circle counts",
                      run("tree_missing",j,r,low,"missing.csv",*extra),
                      want[:2+2*r-low])
                missing.append(sorted((tmp/"missing.csv").read_text().splitlines()))
            assert missing[0]==missing[1]
    match("raw_pairs", run("raw_pairs", 10), subset("raw_pairs", through(10)))
    match("maximal", run("raw_pairs", 10, 1, "--maximal"), subset("maximal", through(10)))
    match("nested", run("nested", "all10"), subset("nested", only(10)))
    match("three final colors",run("check_triple",*range(10,18)),
          subset("triple_dictionary",through(17)))
    subprocess.run([sys.executable,"-B",HERE/"verify_triple_dictionary.py",
                    "--binary",bin_dir/"lift_lanes"],check=True)
    match("paths and phases",run("walk_matches",8),subset("walk_matches",through(8)))
    match("padded extrema",run("padded_extrema",11,34,"max","single"),subset("padded_max"))
    match("entropy extrema",run("walk_spread",12),subset("walk_spread",through(12)))
    for verify,binary in (("verify_walk_limits.py","walk_limits"),
                          ("verify_walk_eight.py","walk_eight")):
        subprocess.run([sys.executable,"-B",HERE/verify,"--binary",bin_dir/binary],
                       check=True)
    subprocess.run([sys.executable,"-B",HERE/"verify_recurrence.py","--through","6",
                    "--bin",bin_dir],check=True)
    match("all colors",run("walk_reach",5,18),subset("walk_reach",through(5)))
    match("all colors direct",run("walk_reach",5,18,"--direct"),
          subset("walk_reach",through(5)))
    match("keys at endpoints",run("walk_reach",5,18,"--keys"),
          subset("walk_keys",through(5)))
    match("canonical path counts",run("walk_typical",10),subset("walk_typical",through(10)))
    match("column increments",run("walk_columns",10),subset("walk_columns",through(10)))
    match("one further trit",run("walk_majorant",10),subset("walk_majorant",through(10)))
    match("two sides of run boundaries",run("cut_walk",24,"--replay"),subset("cut_walk",through(24)))
    match("forward reading of the walk",run("walk_words",24),subset("walk_words",through(24)))
    match("all forward codes",run("walk_words",9,"--all"),subset("walk_all",through(9)))
    match("fixed colors and resets",run("walk_fixed",10),subset("walk_fixed",through(10)))
    match("trit entropies for the walk",run("walk_entropy",10),subset("walk_entropy",through(10)))
    match("parity lists of the walk",run("walk_phases",12),
          subset("walk_phases",lambda m,h,n,*r:int(h)+int(n)<=12))
    match("relative tile lengths",run("relative_lengths",13),subset("relative_lengths",through(13)))
    match("shifted tile lengths",run("relative_lengths",13,"--shifted"),subset("relative_shifted",through(13)))
    match("paired", run("paired", "all10", "p10."), subset("paired", only(10)))
    match("phase_certificate", run("phase_certificate", 9, "all", 10, "lengths", "p10.", "moments"),
          subset("phase_certificate", through(9)))
    match("lengths", tmp/"lengths", subset("lengths", through(10)))
    match("moments", tmp/"moments", subset("moments10"))
    with (tmp/"all10").open("rb") as stream:
        header, data = stream.readline(), stream.read()
    assert max(data) < 16 and len(data) == 2048
    (tmp/"low.nib").write_bytes(header + bytes(a+16*b for a, b in zip(data[::2], data[1::2])))
    from verify_orientation import edge as edge_scores, literal as literal_scores, HEADER as scores_header
    target = edge_scores(10)
    for depth in (1, 4, 7, 8):
        match("top two signed scores", run("orientation_edge", "low.nib", depth, 64), target)
    for initial in (False, True):
        opts = ["--initial"] if initial else []
        target = [scores_header]
        for (paired,h,n),(score,best,at) in literal_scores(9,10,initial).items():
            target.append(f"{paired},{h},{n},{2*3**n+initial},{score},{best},{at}")
        for group in (0, 9, 12):
            match("orientation scores", run("orientation", 9, 0, 10, 1, group, *opts), target)
        (tmp/"signed").write_text("\n".join(target)+"\n")
        for depth in (6, 9):
            assert run("orientation_replay","signed",depth,*opts) == [f"{2*(len(target)-1)} exact values verified"]
    target = subset("factor_scores", lambda origin, mode, k, *_: int(k) <= 16)
    for opts in ([], ["--forward"]):
        match("all-word scores", run("factor_scores", 16, 21, 12, *opts), target)
    (tmp/"scores").write_text("\n".join(target)+"\n")
    replay = subset("factor_starts", lambda origin, mode, n, *_: int(n) <= 2**16)
    match("literal record words", run("factor_replay", "scores"), replay)
    for cut in (1, 5, 9):
        run("wide_moments", "low.nib", cut, "low")
        match("wide moments", tmp/"low.moments.csv", subset("moments10"))
        match("wide lengths", tmp/"low.lengths.csv", subset("lengths", only(10)))
        match("wide paired", tmp/"low.paired.csv", subset("paired", only(10)))
        match("wide phase", tmp/"low.phase.csv", subset("phase_certificate", only(10)))
    match("prefix", run("prefix", 14, 11), subset("prefix", through(14)))
    match("departures", run("departures", 15, 32029), subset("prefix_records"))
    match("long_scan", run("long_scan", 14, 11, tmp, "cuts"), subset("prefix", through(14)))
    for n in (12, 13, 14):
        match("survey", tmp/f"g{n}.csv", subset("global", only(n)))
    match("sign_census", run("sign_census", 14, 16, DATA/"prefix.csv"), subset("signs", through(14)))
    for depth in (15, 18):
        path = tmp / f"measure{depth}.csv"
        match("sign_census measure", run("sign_census", 16, depth, "--measure", path),
              subset("signs", through(16)))
        match("new extrema", path, subset("prefix", through(16)))
    match("longer survey", run("long_scan", 17, 15, tmp, "cuts17"), subset("prefix", through(17)))
    from verify_automata import test_blocks
    run("initial_pairs", 17, 5, "wide", "bonus", "bonus_spans", 48)
    assert subset("extra_pairs", only(5)) == [
        line for i, line in enumerate((tmp/"bonus").read_text().splitlines())
        if not i or line.startswith("5,")]
    for widths in ((143, 196, 241), (155, 156), (149,)):
        test_blocks(run("automaton_blocks", "cuts17", 6, 2*3**10, *widths))
    match("own-height locate", run("locate", 17, "cuts17", DATA/"witnesses.csv"),
          subset("positions", only(17)))
    for depth in (9, 14, 17):
        match("two-height census", run("wide_counts", 17, depth, "cuts17", "wide", 256, 33),
              subset("global", lambda h, *_: int(h) in (16, 17)))
        if depth == 9:
            run("initial_pairs", 17, 33, "wide", "early", "spans")
            match("projected phase pairs", tmp/"early",
                  subset("initial_pairs", lambda h, t, p, k, j, x, y, *_:
                         int(h) <= 33 and int(y) < 2*3**17))
            subprocess.run([sys.executable, "-B", HERE/"verify_collisions.py", "--base", "17",
                            "--raw", tmp/"early", tmp/"spans"], check=True)
        for n in (16, 17):
            import type_profile
            if depth == 9:
                match("raw early cuts", tmp/f"wide{n}.starts", run("raw_early", n, 256))
            path = tmp/f"wide{n}.nib"
            run("global", n, f"bytes{n}")
            with path.open("rb") as stream:
                original = stream.readline() + b"".join(type_profile.blocks(stream, True))
            assert original == (tmp/f"bytes{n}").read_bytes()
            match("observed nibbles", run("observed", "wide", n, n, depth, "--nibbles"),
                  subset("observed", only(n)))
            match("cut nibbles", run("cut_profile", "wide", n, n, "--nibbles"),
                  subset("cut_profile", only(n)))
            run("wide_moments", path, depth, "multi")
            match("two-height moments", tmp/"multi.paired.csv", subset("paired", only(n)))
            match("two-height lengths", tmp/"multi.lengths.csv", subset("lengths", only(n)))
            match("two-height phase", tmp/"multi.phase.csv", subset("phase_certificate", only(n)))
            match("four orientations", run("nested", path, "--four"), subset("nested", only(n)))
            match("ordinary nibbles", run("nested", path), subset("nested", only(n)))
            if avx:
                match("batch nibbles", run("nested", path, "--batch"), subset("nested", only(n)))
                for k in (6, 10, 14, n-1):
                    match("batch uneven split", run("nested", path, k, "--batch"),
                          run("nested", path, k))
    change_and_circle_tests(run, tmp)
    word_tests(run, tmp)
    for last, depth in ((16, 15), (17, 16)):
        path = tmp / f"lanes-{depth}.csv"
        match("sign_census lanes", run("sign_census", last, depth, "--lanes", path, "cuts17"),
              subset("signs", through(last)))
        match("pipelined extrema", path, subset("prefix", through(last)))
    run("parallel_aligned", 13, "cuts", tmp)
    import join_aligned
    for n in (12, 13):
        match("parallel_aligned", tmp/f"a{n}.csv", subset("aligned", only(n)))
        rows = list(join_aligned.unpack(run("aligned_lanes", n, "cuts")))
        match("aligned_lanes", join_aligned.join(rows), subset("aligned", only(n)))
        end = rows[0]["job1"]
        if end > 2:
            parts = [r for a,b in ((0,end//2),(end//2,end))
                     for r in join_aligned.unpack(run("aligned_lanes", n, "cuts", a, b))]
            match("aligned_lanes partitions", join_aligned.join(parts), subset("aligned", only(n)))
    base = join_aligned.prefix(subset("aligned", only(12)))
    extra = join_aligned.unpack(run("aligned_lanes", 13, "cuts", "--after-even"))
    match("aligned_lanes extension", join_aligned.join(extra, base), subset("aligned", only(13)))
    match("locate", run("locate", 13, "cuts", DATA/"witnesses.csv"), subset("positions", only(13)))

    match("phase_powers", run("phase_powers", 8, 96), subset("phase_powers", through(8)))
    match("phase_cycles", run("phase_cycles", 10), subset("phase_cycles", through(10)))
    from verify_cochains import certified, HEADER
    table = certified(run("phase_projection", 9))
    match("phase_projection", [",".join(HEADER)] + [",".join(map(str, v)) for v in table],
          subset("phase_projection", through(9)))
    match("weighted_powers", run("weighted_powers", 7, 144), subset("weighted_powers", through(7)))
    match("phase_trace", run("phase_trace", 8, 18), subset("phase_trace", through(8)))
    match("alternating", run("alternating", 12, 3),
          subset("alternating", lambda h, k, *_: int(h) <= 12 and int(k) <= 3))
    for prog in ("alternating_blocks", "portable_blocks"):
        for k in range(3):
            result = run(prog, 8, 12, k)
            start = int(result[1].split(",")[0])
            assert start <= 9
            match(prog, result, subset("alternating",
                  lambda h, j, *_: start <= int(h) <= 12 and int(j) == k))
    match("odd_pairs", run("odd_pairs", 10, 6),
          subset("odd_pairs", lambda h, k, *_: int(h) <= 10 and int(k) <= 6))
    match("returns", run("returns", 10, 20),
          subset("returns", lambda lag, h, *_: int(lag) <= 20 and int(h) <= 10))
    lag_list="".join(f"{i}\n" for i in range(2,101,2))
    t=run("triple_driver",16,2,100,"driver.csv")
    ref=run("returns",16,100,"--triples",2,stdin=lag_list)
    assert len(t)==13 and all(r.split(",")[3]=="1" for r in t[1:])
    match("direct triple drivers",sorted(t),sorted(ref))
    four=run("triple_driver",12,2,176,"four.audit","--four")
    assert len(four)==61 and min(int(v.split(",")[0]) for v in four[1:])==130
    check=run("returns",12,176,"--triples",2,
              stdin="".join(f"{i}\n" for i in range(2,177,2)))
    expected=sorted(r for r in check[1:] if int(r.split(",")[3])>=2)
    def collapse(r):
        v=r.split(",")
        assert int(v[4])<int(v[5])<int(v[0])
        return ",".join(v[:5]+v[6:])
    match("four returning cuts",sorted(map(collapse,four[1:])),expected)
    # Reproduce a positive hit in the continuation scan.
    with gzip.open(DATA/"triple1536_cases.csv.gz","rt") as f:
        title=next(f)
        for _ in range(1243):
            selected=next(f)
    hit=(DATA/"fourth.csv").read_text().splitlines()
    assert hit[1].startswith("1243,2594,")
    for flags in ([],["--replay"]):
        run("triple_continue",2594,"again",*flags,stdin=title+selected)
        match("fourth occurrence",tmp/"again",[hit[0],"1,"+hit[1].split(",",1)[1]])
    cases="\n".join(t)+"\n"
    (tmp/"t.csv").write_text(cases)
    lift=run("triple_lift",16,23,12,stdin=cases)
    images=run("triple_images",16,23,stdin=cases)
    assert [x.split(",")[:3] for x in lift]==[x.split(",")[:3] for x in images]
    guards=run("triple_windows","t.csv",stdin="\n".join(lift)+"\n")
    from verify_triples import literal as guard_lengths
    assert len(guards)==2*len(lift)-1
    for g in guards[1:]:
        i,h,phi,x,a,b=map(int,g.split(","))
        seed=int(t[i].split(",")[1])+48
        assert (x,a,b)==guard_lengths(seed,h,phi)
    match("image length charge",run("image_charge",9,11,960,970,975,980,985,990),
          subset("image_charge",only(9)))
    match("physical distances", run("distance_fibres", 15, 9, DATA/"lag16_driver.txt"),
          subset("distance_fibres", lambda name, h, *_: int(h) <= 15))
    for first in (2, 14):
        match("lifted returns", run("returns", 10, 20, "--lifted", first),
              subset("returns", lambda lag, h, *_: first <= int(lag) <= 20 and int(h) <= 10))
        match("six-letter return blocks", run("returns", 14, 30, "--blocks", first),
              subset("returns", lambda lag, h, *_: first <= int(lag) <= 30 and int(h) <= 14))
    stems = subprocess.check_output([sys.executable, "-B", HERE/"fixed_stems.py", "24"], text=True)
    match("fixed", run("fixed", 16, 12, stdin=stems),
          subset("fixed", lambda d, h, *_: int(h) <= 16))

    for name, args in (("strong", []), ("single", ["--single"])):
        with gzip.open(DATA / (name+"_hist.csv.gz"), "rt") as records:
            sample = [next(records).rstrip()]
            for line in records:
                if int(line.split(",")[0]) > 14:
                    break
                sample.append(line.rstrip())
        for cutoff in (8, 14):
            path = tmp / f"{name}-{cutoff}.csv"
            match(name, run("complexity", 14, cutoff, path, *args), subset(name+"_levels", through(14)))
            match(name+" histograms", path, sample)
    from verify_marked_mass import HINGES, from_hist, hist
    from verify_complexity import extend
    from collections import Counter
    for family,args in (("B",[]),("C",["--single"])):
        seed = [b"\x01\x02", b"\x02\x01"] if family=="B" else [b"\x01", b"\x02"]
        expected=[HINGES]
        for h in range(7):
            path=tmp/f"tree-{family}-{h}.csv"
            run("complexity", 9, 7, path, *args, "--literal", h)
            words=seed
            for i in range(9):
                words=[extend(w,c,i<9-h) for w in words for c in (1,2)]
            lengths=Counter(map(len,words))
            data=list(hist(path))
            assert lengths=={x:t for j,x,t in data if j==9}
            expected.append(",".join(map(str,from_hist(family,9,h,165,data))))
        for cutoff in (6,9):
            match("marked lengths",run("mixed_lengths",9,cutoff,6,165,family),expected)
    with gzip.open(DATA / "seed_hist.csv.gz", "rt") as records:
        sample = [next(records).rstrip()]
        for line in records:
            if int(line.split(",")[0]) > 14:
                break
            sample.append(line.rstrip())
    for cutoff in (7, 13):
        path = tmp / f"seed-{cutoff}.csv"
        match("seed_hist", run("seed_hist", 14, cutoff, path), subset("seed_levels", through(14)))
        match("seed-2 histograms", path, sample)
    match("smooth_bound", run("smooth_bound", 12, 8, 240, 7, 0, 2048, 2), subset("bound12"))
    match("word gap bound", run("smooth_bound", 16, 8, 550, 11, 0, 32768, 2),
          subset("gap_bound16"))
    ranges16 = [x for i in range(0, 32768, 4096) for x in (i, i+4096)]
    match("word gap full audit", run("bound_sample", 16, 8, 550, 13, *ranges16),
          subset("gap_bound16_samples"))
    batch = run("bound_batch", 12, 8, 240, 7, 8, 0, 2048, 2)
    match("bound_batch", [",".join(row.split(",")[:10]) for row in batch], subset("bound12"))
    for prog in ("stack_bound", "full_stack"):
        match(prog, run(prog, 12, 8, 400, 7, 8, 0, 4096, 2), subset("stack12"))
    for mode, stem, q, price, end, ref in (("final", "bound", 240, 127, 2048, "bound_sample"),
                                           ("stack", "stack", 400, 381, 4096, "stack_sample")):
        for prog in (("charged", "gather") if avx else ("charged",)):
            for level in (5, 9, 12):
                match(prog+" "+mode, run(prog, mode, 12, 8, q, price, 7, level, 0, end, 2),
                      subset("fixed_"+stem+"12"))
        ranges = [x for i in range(0, end, 256) for x in (i, i+256)]
        for toll in ([], [price]):
            name = ("fixed_" if toll else "")+stem+"12_samples"
            match(ref, run(ref, 12, 8, q, 10, *toll, *ranges), subset(name))
    expected = run("charged", "final", 18, 9, 710, 1475, 11, 17, 0, 131072, 4)
    paired = run("charged", "final", 18, 8, 330, 990, 8, 17, 0, 131072, 2)
    for prog in (("folded", "folded_gather") if avx else ("folded",)):
        for level in (3, 9, 12):
            match(prog+" full", run(prog, 12, 8, 240, 127, 7, level, 0, 2048, 2, 2),
                  subset("fixed_bound12"))
        for level in (12, 14, 15, 17, 18):
            match(prog+" larger", run(prog, 18, 9, 710, 1475, 11, level, 0, 131072, 4, 2),
                  expected)
        for level in (15, 18):
            rows = run(prog, 18, 8, 330, 990, 8, level, 0, 65536, 2, 2, "--pairs")
            matches = rows[:1] + sorted(rows[1:], key=lambda r: int(r.split(",")[3]))
            match(prog+" paired", matches, paired)
    print("Small native replays passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--bin", type=Path, default=HERE/"build")
    cli.add_argument("--gather", action="store_true", help="also run the AVX-512F/BW tests")
    args = cli.parse_args()
    with tempfile.TemporaryDirectory() as d:
        test(args.bin.resolve(), Path(d), args.gather)
