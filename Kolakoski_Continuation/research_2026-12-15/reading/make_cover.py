#!/usr/bin/env python3
"""Reading edition of the shortest-circle calculations."""
import argparse
from pathlib import Path

from make_count import render
from report_data import table

NAMES=["cover_tree","cover_paths","cover_support","cover_balance","cover_plateau","cover_faces"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | The shortest circles},pdfsubject={Covering the smooth language with and without extra windows}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{The shortest circles}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{The shortest circles}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOFS FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont The shortest circles}\par
\vspace{2mm}
{\large How many digits on a circle suffice to show every smooth word of length \(n\)? Read one window from each site, wrapping at the end.}\par
\vspace{1mm}
\begin{tikzpicture}[x=1cm,y=1cm]
\fill[Light] (0,0) rectangle (16.1,2.6);
\fill[Sea] (0,0) rectangle (.09,2.6);
\node[anchor=west,text width=15.1cm,align=left] at (.34,1.3) {%
\textsf{\textbf{When can the counts differ?}}\enspace If extra words are allowed, every shortest circle has equally many ones and twos. If every window must be smooth, the first exception is \(n=52\). A shortest circle has 4,366 sites and can have 2,184 twos.};
\end{tikzpicture}\par
In the classical sequence, repeated differentiation by trimmed run lengths never gives three equal consecutive digits. This property defines smooth finite words. Write \(P(n)\) for their number at length \(n\). At least \(P(n)\) sites are necessary, but repeated windows may be unavoidable.\par
\vspace{1.5mm}
{\sffamily\bfseries\color{Sea}Minimum number of sites per required word}\par
{\small The lines show exact minima divided by \(P(n)\) at each integer length from 10 to 300.}\par
%CHART%
{\small At \(n=1{,}019\) the circle has to show 7,178,510 words. It needs at least 9,563,954 sites when extra words are allowed and 9,565,938 if every window must be smooth. Both bounds are attained. The companion archive includes the circles and certificates.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
{\sffamily\bfseries\color{Sea}Proofs and computations}\par
%LINKS%
{\small These results concern finite samples. Ordinary half-density of the classical sequence remains open.}\par
"""


def front():
    data=[list(map(int,r.values())) for r in table("cover_tours") if 10<=int(r["n"])<=300]
    assert [d[0] for d in data]==list(range(10,301))
    lines=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]"]
    for i in range(5):
        y=i*.78
        lines.append(r"\draw[Faint] (15.35,"+str(y)+")--(1,"+str(y)+r") node[left,text=Stone]{"+f"{1+i*.25:.2f}"+"};")
    def x(n):
        return 1+(n-10)*14.35/290
    for n in [10,50,100,150,200,250,300]:
        lines.append(r"\node[below,text=Stone] at ("+str(x(n))+",0){"+str(n)+"};")
    for j,c,t,u in [(4,"Coral","Only smooth windows",8.3),(3,"Sea","Extra words allowed",3.3)]:
        points=" ".join(f"({x(row[0]):.4f},{3.12*(row[j]/row[1]-1):.4f})" for row in data)
        lines.append(r"\draw["+c+r",line join=round,line width=.85pt] plot coordinates {"+points+"};")
        lines.append(r"\draw["+c+r",line width=1.5pt] ("+str(u)+",3.54)--("+str(u+.65)+r",3.54) node[right,text=Ink]{"+t+"};")
    lines.append(r"\end{tikzpicture}\end{center}")
    return INTRO.replace("%CHART%","\n".join(lines))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,NAMES,"cover",front())


if __name__=="__main__":
    main()
