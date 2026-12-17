#!/usr/bin/env python3
"""Short edition of the boundary walk, with paths and site shares."""
import argparse
from pathlib import Path

from make_count import render
from report_data import walk_chart

INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | A walk along run boundaries},pdfsubject={Fair digits and nonuniform sites}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Run boundaries}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{A walk along run boundaries}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOFS FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont A walk along run boundaries}\par
\vspace{2mm}
{\large A walk can see independent fair digits at every step and still miss most sites with high probability.}\par
Remove the initial 1 of the classical sequence and number the remaining sites from zero. Start at site 1. From site \(i\), look at the run numbered \(i\), counting from zero. Toss a fair coin to visit either its first site or the last site of the preceding run.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}How sixteen paths reach nine sites}\par
{\small The circles give the number of paths to each site. Color gives the digit, \textcolor{Coral}{\textbf{1}} or \textcolor{Sea}{\textbf{2}}. Every circle has one child of each color in the next row.}\par
%TREE%
{\sffamily\bfseries\color{Sea}Which sites attract more paths than average?}\par
{\small At each step, keep the sites reached by more than the mean number of paths. Compare their share of all sites with their share of all paths. The gap is the total variation distance.}\par
%CHART%
{\small At step 42, just \(19.95\%\) of the sites receive \(81.90\%\) of the paths. We prove the gap tends to one exponentially fast. Ordinary half-density for the original word remains open.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
%LINKS%
{\small The second paper shows how to distinguish the two kinds of sampling even when only the string starting at the observed site is available.}\par
"""


def tree():
    w=[2,2]
    S=[0,2]
    for i in range(1,10):
        w+=[2-(i&1)]*w[i]
        S.append(len(w))
    edges=[]
    nodes=[]
    counts=[0,1]
    a=(1,2,4,6,9)

    def coord(j,i):
        return f"({8.6+13.3*((i-.5)/a[j]-.5):.4f},{4.1-1.02*j:.2f})"

    for j,k in enumerate(a):
        assert len(counts)==k+1 and sum(counts)==2**j
        nodes.append(r"\node[anchor=west,text=Stone] at (.15,"+str(4.1-1.02*j)+
                     ") {"+("Step " if j else "Start ")+(str(j) if j else "")+"};")
        if j+1<len(a):
            nxt=[0]*(a[j+1]+1)
        for i in range(1,k+1):
            c="Sea" if w[i]==2 else "Coral"
            nodes.append(r"\fill["+c+"] "+coord(j,i)+
                         r" circle (.28) node[text=white] {\bfseries "+str(counts[i])+"};")
            if j+1<len(a):
                for t in (S[i]-1,S[i]):
                    nxt[t]+=counts[i]
                    edges.append(r"\draw[Stone!50,line width=.7pt] "+coord(j,i)+"--"+coord(j+1,t)+";")
        if j+1<len(a):
            counts=nxt
    return "\n".join([r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\small]",
                      *edges,*nodes,r"\end{tikzpicture}\end{center}"])


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    intro=INTRO.replace("%TREE%",tree()).replace("%CHART%",walk_chart())
    render(work,["cut_walk","walk_words"],"walk",intro)


if __name__=="__main__":
    main()
