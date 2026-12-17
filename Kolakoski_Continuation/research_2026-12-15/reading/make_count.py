#!/usr/bin/env python3
"""Reading edition for the single count criterion and its finite census."""
import argparse
import csv
from collections import Counter
from pathlib import Path
import re
import subprocess

from build_book import HERE,NOTES,address,note,raw

NAMES=["single_count","persistent_marks","band_counts","capped_words"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Counting forward matches},pdfsubject={A sufficient condition for ordinary half-density}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Counting forward matches}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Counting forward matches}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOF FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont Counting forward matches}\par
\vspace{2mm}
{\large Does the fraction of twos in \(122112122122\ldots\) approach one half? The question is open. Here is one way to reduce it to a count on ordinary strings.}\par
\vspace{1mm}
\begin{tikzpicture}[x=1cm,y=1cm]
\fill[Light] (0,0) rectangle (16.1,2.35);
\fill[Sea] (0,0) rectangle (.09,2.35);
\node[anchor=west,text width=15.15cm,align=left] at (.34,1.2) {%
\textsf{\textbf{A sufficient condition}}\enspace Choose a uniform start among the first \(2\cdot3^N\) sites after the initial 1. Count starts with the same stopped string, including the chosen start. If this count divided by \(N/\log(N+1)\) tends to zero in probability, half-density follows.};
\end{tikzpicture}\par
Read forward until \(N\) trimmed run derivatives leave one digit or until a cap of \(\lfloor s(3/2)^N\rfloor\) digits. Use any one fixed \(s\ge1\). Each rule uses only the digits at and after the chosen site. The argument also covers prefix lengths between the sample sizes.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}Try it at depth two}\par
{\small Remove the initial 1 and number the remaining sites from zero. At starts 0 and 9, the first four digits are \(2211\). Trimming gives \(22\), then \(2\). With a cap of 13, these two starts are the only ones among the first 18 that give this stopped string. Both have count 2.}\par
\vspace{2mm}
{\sffamily\bfseries\color{Sea}Share of starts by number of matches at depth %N%}\par
{\small Both panels use the same %D% starting positions. The vertical scales agree. The horizontal bins differ because the cap changes how many copies are found.}\par
%CHART%
{\small The mean counts were %M1% and %M6%. With the larger cap, every string stopped by the derivative rule. These are finite results. They leave open how the counts grow with depth.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
{\sffamily\bfseries\color{Sea}Read the argument}\par
%LINKS%
{\small The band test in paper 3 allows a linear scale across a growing set of heights. The archive includes the checks and tables.}\par
"""


def front():
    with (NOTES/"data/capped_words.csv").open() as f:
        values={(int(v["N"]),int(v["scale"])):{k:int(r) for k,r in v.items()}
                for v in csv.DictReader(f)}
    N=max(n for n,_ in values)
    D=2*3**N
    counts={s:Counter() for s in (1,6)}
    with (NOTES/"data/capped_hist.csv").open() as f:
        for row in csv.DictReader(f):
            j,s,n,h,b,m,c=map(int,row.values())
            if j==N and s in counts and m:
                counts[s][m]+=m*c
    assert values[N,6]["reach_C_sites"]==D
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    for s,o,c in [(1,.78,"Sea"),(6,8.69,"Coral")]:
        r=values[N,s]
        assert sum(counts[s].values())==D
        assert sum(t*m for m,t in counts[s].items())==r["pairs"]
        assert max(counts[s])==r["peak"]
        points=([1,20,30,40,50,60,70,80] if s==1 else [1,2,3,4,5,6,7,8])
        lines.append(r"\node[anchor=west,text=Ink] at ("+f"{o-.08},4.1"+r") {\bfseries "+
                     f"{r['n']:,} digits"+r"\enspace\textcolor{Stone}{\normalfont\sffamily\scriptsize Cap at \(s="+str(s)+r"\)}};")
        for i in (0,10,20,30,40):
            tag=(r" node[left,text=Stone]{"+str(i)+r"\%}" if s==1 else "")
            lines.append(r"\draw[Faint] ("+f"{o+7.14},{i*.085}"+")--("+f"{o},{i*.085}"+")"+tag+";")
        for k,(lo,hi) in enumerate(zip(points,points[1:]+[10**9])):
            mass=sum(v for x,v in counts[s].items() if lo<=x<hi)/D
            assert 0<=mass<=.4
            x=o+(.5+k)*7.14/8
            label=f"{lo}+" if k==7 else ("1–19" if k==0 and s==1 else str(lo) if s==6 else f"{lo}–{hi-1}")
            lines.append(r"\fill["+c+"] ("+f"{x-.315},0"+") rectangle ("+f"{x+.315},{8.5*mass}"+");")
            lines.append(r"\node[below,text=Ink] at ("+f"{x},0"+r") {"+label+"};")
    lines+=[r"\end{tikzpicture}\end{center}"]
    return (INTRO.replace("%D%",f"{D:,}").replace("%N%",str(N))
            .replace("%M1%",f"{values[N,1]['pairs']/D:.6f}")
            .replace("%M6%",f"{values[N,6]['pairs']/D:.6f}")
            .replace("%CHART%","\n".join(lines)))


def render(work,names,stem,intro):
    style=(HERE/"book-style.tex").read_text().replace("Back to part \\SectionNo","Contents")
    (work/"book-style.tex").write_text(style)
    items,links=[],[]
    for i,name in enumerate(names,1):
        title,src=note(NOTES/(name+".md"),work,True)
        code=f"{i:02d}"
        dest=address(name)
        links.append(r"\ArticleLine{"+code+"}{"+dest+"}{"+raw(title)+"}")
        content=src.read_text()
        # The short edition includes only internal links to the included notes.
        def ref(m):
            if m[1] in {"note-"+address(n) for n in names}:
                return r"\hyperlink{"+m[1]+"}"
            return ""
        content=re.sub(r"\\hyperlink\{(note-[a-z0-9-]+?)(?:--[^}]*)?\}",ref,content)
        content=re.sub(r"\\href\{[^}]*\}","",content)
        items+=[r"\NoteOpen{"+code+"}{"+dest+"}{"+raw(title)+"}",content,
                r"\NoteEnd{"+raw(name)+".md}"]
    base=intro.replace("%LINKS%","\n".join(links))
    (work/(stem+".tex")).write_text(base+"\n".join(items+[r"\end{document}"]))
    for _ in range(2):
        subprocess.run(["xelatex","-interaction=nonstopmode","-halt-on-error",
                        "-no-shell-escape",stem+".tex"],cwd=work,check=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,NAMES,"count",front())


if __name__=="__main__":
    main()
