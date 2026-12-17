#!/usr/bin/env python3
"""Reading edition of the ordinary substring tests."""
import argparse
from collections import Counter
from pathlib import Path
from math import ceil

from make_count import render
from report_data import table

NAMES=["before_expansion","plain_substrings","single_count","persistent_marks"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Counting ordinary substrings},pdfsubject={Conditional tests for digit and word frequencies}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Counting ordinary substrings}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Counting ordinary substrings}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOF FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont Counting ordinary substrings}\par
\vspace{2mm}
{\large Take a random start in \(W=221121\ldots\), the classical sequence without its initial 1. How many other starts give exactly the same next digits?}\par
\vspace{1mm}
\begin{tikzpicture}[x=1cm,y=1cm]
\fill[Light] (0,0) rectangle (16.1,2.65);
\fill[Sea] (0,0) rectangle (.09,2.65);
\node[anchor=west,text width=15.15cm,align=left] at (.34,1.325) {%
\textsf{\textbf{Proposed implication}}\enspace Sample \(D_N=2\cdot3^N\) starts. If the global count grows more slowly than \(N/\log(N+1)\) in probability, the digit 2 has limiting frequency \(1/2\). A second count tests whole word distributions. Whether the counts obey the required bounds remains open.};
\end{tikzpicture}\par
With \(q=3/2\) and \(k=\lfloor N/3\rfloor\), compare \(\lfloor q^k\rfloor\) digits within each aligned block of \(D_k\) starts. Globally compare \(\min(\lfloor q^N\rfloor,\lceil D_N/T_N\rceil)\) digits. Find \(T_N\) by taking the ceiling inverse of the prefix sum \(N\) times from \(D_N\). Include the sampled start in both counts and allow the digits to extend past either boundary.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}A common sample of %D% starts}\par
{\small At \(N=%N%\) the endpoint was \(T_N=%T%\). Each bar gives the share of starts in a range of match counts. The local experiment used %BLOCKS% blocks.}\par
%CHART%
{\small The global mean was %M1% and the local mean was %M2%. The largest counts were %P1% and %P2%. These are finite observations.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
{\sffamily\bfseries\color{Sea}Read the argument}\par
%LINKS%
{\small The first note proves the proposed rates. The second gives variations and measurements. The last two develop the alternative stopping rule and the overlap argument for digits. The companion calculator \texttt{ordinary\_test.py} works directly with the digits.}\par
"""


def front():
    row=list(table("plain_tests"))[-1]
    n,k,width,d,t,w,blocks,gp,gmax,lp,lmax=map(int,row.values())
    assert k==n//3 and d==2*3**n and width==min(3**n>>n,(d+t-1)//t)
    small=[r for r in table("plain_blocks") if int(r["N"])==n and int(r["h"])==k]
    assert len(small)==1 and int(small[0]["n"])==w
    local=dict(enumerate(map(int,small[0]["site_histogram"].split()),1))
    full=Counter()
    for r in table("capped_hist"):
        j,s,cap,h,b,m,c=map(int,r.values())
        if n==j and s==1 and m and c:
            assert cap==width
            full[m]+=m*c
    groups=[]
    for counts,pairs,peak in [(full,gp,gmax),(local,lp,lmax)]:
        assert sum(counts.values())==d and max(counts)==peak
        assert sum(t*m for m,t in counts.items())==pairs
        bars=[0]*8
        for m,c in counts.items():
            bars[min(m//10,7)]+=c
        assert sum(bars)==d
        groups.append(bars)
    step=max(1,ceil(25*max(map(max,groups))/d))
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    labels=["1--9"]+[f"{10*i}--{10*i+9}" for i in range(1,7)]+["70+"]
    for bins,x0,name,length,color in [(groups[0],.78,"Global",width,"Sea"),
                                      (groups[1],8.69,"Local",w,"Coral")]:
        lines.append(r"\node[anchor=west,text=Ink] at ("+f"{x0-.08},3.62"+r") {\bfseries "+name+
                     r"\enspace\textcolor{Stone}{\normalfont\sffamily\scriptsize "+
                     f"{length:,} digits"+r"}};")
        for i in range(5):
            label=(r" node[left,text=Stone]{"+str(i*step)+r"\%}" if x0<1 else "")
            lines.append(r"\draw[Faint] ("+f"{x0+7.16},{i*.75}"+")--("+f"{x0},{i*.75}"+")"+label+";")
        for j,c in enumerate(bins):
            x=x0+(j+.5)*7.16/8
            y=75*c/(d*step)
            assert 0<=y<=3
            lines.append(r"\fill["+color+"] ("+f"{x-.32},0"+") rectangle ("+f"{x+.32},{y}"+");")
            lines.append(r"\node[below,text=Ink,font=\sffamily\tiny] at ("+f"{x},0"+") {"+labels[j]+"};")
    lines.append(r"\end{tikzpicture}\end{center}")
    return (INTRO.replace("%D%",f"{d:,}").replace("%N%",str(n)).replace("%T%",f"{t:,}")
            .replace("%M1%",f"{gp/d:.6f}").replace("%M2%",f"{lp/d:.6f}")
            .replace("%P1%",str(gmax)).replace("%P2%",str(lmax)).replace("%BLOCKS%",f"{blocks:,}")
            .replace("%CHART%","\n".join(lines)))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    work=p.parse_args().work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,NAMES,"plain",front())
