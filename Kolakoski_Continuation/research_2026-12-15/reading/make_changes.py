#!/usr/bin/env python3
"""Reading edition of the unequal-neighbor calculations."""
import argparse
from pathlib import Path

from make_count import render
from report_data import table

NAMES=["bulk_pointwise","bulk_counts","bulk_sides","bulk_equivalence",
       "bulk_individual_windows","dirichlet","dirichlet_windows",
       "bulk_changes","bulk_variance","bulk_windows"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Unequal neighbors},pdfsubject={Counting changes in finite smooth words}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Unequal neighbors}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Unequal neighbors}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOFS FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont Unequal neighbors}\par
\vspace{2mm}
{\large Pick a smooth word of length \(n\) uniformly. Pick one of its \(n-1\) adjacent pairs uniformly. How often do the two digits differ?}\par
\vspace{1mm}
\begin{tikzpicture}[x=1cm,y=1cm]
\fill[Light] (0,0) rectangle (16.1,2.25);
\fill[Sea] (0,0) rectangle (.09,2.25);
\node[anchor=west,text width=15.1cm,align=left] at (.34,1.125) {%
\textsf{\textbf{At least two thirds}}\enspace whenever \(n\) is a multiple of three or one more than a multiple of three. At every length \(n\ge2\) the shortfall is at most \(2/((n+4)(n-1))\).};
\end{tikzpicture}\par
A word on 1 and 2 is smooth if it never develops three equal consecutive digits under repeated differentiation. Each step reads the lengths of runs and removes exposed singleton runs at the two ends of the list.\par
\vspace{1.5mm}
{\sffamily\bfseries\color{Sea}Where the probability falls below two thirds}\par
{\small The bars show \(3A(n)-2(n-1)P(n)\), where \(P(n)\) counts words and \(A(n)\) totals their changes.}\par
%CHART%
{\small The seven negative values shown are the only ones through length 300. At length 100,000 the probability exceeds two thirds by \(3.60\times10^{-8}\). If the upper limit along multiples of three is two thirds, a uniform word at each large length has digit proportions close to one half with high probability.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
{\sffamily\bfseries\color{Sea}Proofs and computations}\par
%LINKS%
{\small Ordinary half-density for the classical infinite sequence remains open.}\par
"""


def front():
    data=[(int(r["n"]),int(r["residual"])) for r in table("bulk_changes")]
    assert [n for n,d in data if n<=300]==list(range(1,301))
    assert [n for n,d in data if n<=300 and d<0]==[2,5,14,20,23,29,32]
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    for val in (-32,0,32,64,96):
        y=val*.024
        c="Stone" if not val else "Faint"
        lines.append(r"\draw["+c+"] (15.65,"+str(y)+")--(.97,"+str(y)+r") node[left,text=Stone]{"+str(val)+"};")
    for n,d in data:
        if not 2<=n<=53:continue
        x=1.15+(n-2)*.28
        y=d*.024
        if d:
            c="Coral" if d<0 else "Sea"
            lines.append(r"\fill["+c+"] ("+f"{x-.105:.3f},0) rectangle ({x+.105:.3f},{y:.3f});")
        if d<0 or n in (40,50):
            c="Coral" if d<0 else "Stone"
            lines.append(r"\node[below,text="+c+"] at ("+str(x)+",-.79){"+str(n)+"};")
    lines.append(r"\node[below,anchor=north east,text=Stone] at (15.65,-1.1) {Word length \(n\)};")
    lines.append(r"\end{tikzpicture}\end{center}")
    return INTRO.replace("%CHART%","\n".join(lines))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,NAMES,"changes",front())


if __name__=="__main__":
    main()
