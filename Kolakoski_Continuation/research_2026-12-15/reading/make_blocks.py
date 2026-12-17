#!/usr/bin/env python3
"""Reading edition of the two-count criteria for growing word lengths."""
import argparse
from collections import Counter
from pathlib import Path

from make_count import render
from report_data import table

NAMES=["two_blocks","two_samples","tile_tails","two_measurements","single_count",
       "marked_letter","fixed_letters"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Two counts for growing words},pdfsubject={A sufficient condition for convergence in total variation}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Two counts for growing words}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Two counts for growing words}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOF FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont Two counts for growing words}\par
\vspace{2mm}
{\large Can repetitions at two scales control every word frequency in the classical sequence \(122112122\ldots\)? This note gives a sufficient condition to test.}\par
\vspace{1mm}
\begin{tikzpicture}[x=1cm,y=1cm]
\fill[Light] (0,0) rectangle (16.1,2.55);
\fill[Sea] (0,0) rectangle (.09,2.55);
\node[anchor=west,text width=15.15cm,align=left] at (.34,1.28) {%
\textsf{\textbf{Proposed result}}\enspace If both counts divided by \(N/\log(N+1)\) tend to zero in probability, every fixed word has its canonical frequency. Tightness gives convergence in total variation even for lengths \(n^{o(1)}\). Both tests remain open.};
\end{tikzpicture}\par
Choose a uniform start in the first \(D_N=2\cdot3^N\) sites after removing the initial 1. Count equal strings globally and within aligned blocks of \(D_k\) sites, \(k=\lfloor N/3\rfloor\). Both counts include the sampled start. At depth \(h=N\) or \(k\), stop when \(h\) trimmed run derivatives leave one digit or after \(\lfloor6(3/2)^h\rfloor\) digits.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}How many matches does a site see?}\par
{\small Both panels use the same %D% starts. Each bar is the share of sites with the indicated count. The two axes use the same scales.}\par
%CHART%
{\small The global and local means were %M1% and %M2%. The figures are finite observations. Tightness would require a single cutoff for any prescribed small tail probability across all sufficiently large samples.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
{\sffamily\bfseries\color{Sea}Read the proofs and check the counts}\par
%LINKS%
{\small The fifth note gives the cutting rule. The last two proofs track a marked letter and allow both counts to grow. The companion files include the tables and checks.}\par
"""


def front():
    row=list(table("block_stops"))[-1]
    n,k,d=map(int,(row["N"],row["h"],row["sites"]))
    assert k==n//3 and d==2*3**n
    local=dict(enumerate(map(int,row["site_histogram"].split()),1))
    full=Counter()
    for v in table("capped_hist"):
        j,s,cap,h,b,m,c=map(int,v.values())
        if n==j and s==6 and m:
            full[m]+=m*c
    means=[]
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    for counts,x0,t,h,color in [(full,.78,"Global",n,"Sea"),(local,8.69,"Local",k,"Coral")]:
        assert sum(counts.values())==d
        means.append(sum(t*m for m,t in counts.items())/d)
        lines.append(r"\node[anchor=west,text=Ink] at ("+f"{x0-.08},3.63"+r") {\bfseries "+t+
                     r"\enspace\textcolor{Stone}{\normalfont\sffamily\scriptsize Depth "+str(h)+r"}};")
        for i in [0,10,20,30,40]:
            label=(r" node[left,text=Stone]{"+str(i)+r"\%}" if x0<1 else "")
            lines.append(r"\draw[Faint] ("+f"{x0+7.14},{i*.075}"+")--("+f"{x0},{i*.075}"+")"+label+";")
        for j in range(1,8):
            mass=(counts.get(j,0) if j<7 else sum(v for i,v in counts.items() if i>=7))/d
            assert 0<=mass<=.4
            x=x0+(j-.5)*7.14/7
            lines.append(r"\fill["+color+"] ("+f"{x-.33},0"+") rectangle ("+f"{x+.33},{7.5*mass}"+");")
            label=str(j) if j<7 else "7+"
            lines.append(r"\node[below,text=Ink] at ("+f"{x},0"+") {"+label+"};")
    lines.append(r"\end{tikzpicture}\end{center}")
    return (INTRO.replace("%D%",f"{d:,}").replace("%M1%",f"{means[0]:.6f}")
            .replace("%M2%",f"{means[1]:.6f}").replace("%CHART%","\n".join(lines)))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,NAMES,"blocks",front())


if __name__=="__main__":
    main()
