#!/usr/bin/env python3
"""Short reading edition on squares and fractional powers."""
import argparse
import csv
import math
from pathlib import Path
import re
import subprocess

from build_book import HERE,NOTES,address,note,raw

NAMES=["smooth_squares","interval_bounds","near_squares"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Near squares},pdfsubject={Powers in smooth words}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Near squares}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Near squares}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOF FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont How far can a repeat go?}\par
\vspace{2mm}
{\large In the Kolakoski sequence, compare two copies of the same string whose starts are \(p\) digits apart. How long can their common string be?}\par
\vspace{2mm}
\begin{tikzpicture}[x=.021mm,y=1mm]
\fill[Sea] (0,0) rectangle (2513,9);
\fill[Light] (2513,0) rectangle (4633,9);
\fill[Sea] (4633,0) rectangle (7146,9);
\node[white] at (1256,4.5) {\sffamily\small\bfseries 2,513 matching digits};
\node[Stone] at (3573,4.5) {\sffamily\small 2,120 in between};
\node[white] at (5890,4.5) {\sffamily\small\bfseries 2,513 matching digits};
\draw[Ink,|<->|] (0,12)--(4633,12) node[midway,above]{\sffamily\small Displacement of 4,633 digits};
\end{tikzpicture}\par
\smallskip
Among displacements through \(10^{1500}\), exactly 75 permit a common length \(n\) of at least \(p/2\). The last is drawn above. It starts at position 2,696,406,246 in \(W=22112122\ldots\), counting from zero. Adding the usual initial 1 gives \(K\). Both words attain all 75 maxima.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}The largest match as a fraction of the displacement}\par
{\small Each point represents a displacement \(28\le p\le10{,}389\) with \(n/p\ge0.41\). Horizontal distances use a logarithmic scale. Nearby points can overlap.}\par
%CHART%
\vspace{-2mm}
{\small The largest fraction here is \(32/57\). At every displacement from 10,390 onward, the gap \(p-n\) exceeds \(0.6p^{0.999948}\). This bound eventually allows fractions above one half.}\par
\vspace{2mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
{\sffamily\bfseries\color{Sea}Read the argument}\par
%LINKS%
{\small The last section gives a separate single-file check through \(10^{100}\). The longer proof uses the finite discrepancy searches in the complete research edition. All three sections concern the full smooth language as well as the two classical sequences. The ordinary half-density question remains open.}\par
"""


def chart():
    with (NOTES/"data/period_optima.csv").open() as f:
        vals=[(int(r["lag"]),int(r["max_match"])) for r in csv.DictReader(f)]
    pts=[(p,n) for p,n in vals if p>=28 and 100*n>=41*p]
    assert len(pts)==128 and sum(p<=2*n for p,n in pts)==61
    assert max((n/p,p,n) for p,n in pts)[1:]==(57,32)
    x=lambda p:13.6*math.log(p/24)/math.log(12000/24)
    y=lambda r:25*(r-.40)
    out=[r"\begin{center}\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\scriptsize]",
         r"\fill[Light] (0,2.5) rectangle (13.6,4.44);"]
    for p in (30,60,120,250,500,1000,2000,4000,10000):
        out.append(r"\draw[Stone!48] ("+str(x(p))+r",0)--++(0,-.08) node[below,text=Stone]{"+f"{p:,}"+"};")
    for i in (40,45,50,55):
        c="Sea" if i==50 else "Stone!40"
        out.append(r"\draw["+c+"] (13.6,"+str((i-40)/4)+r")--(0,"+str((i-40)/4)+
                   r") node[left,text=Stone]{0."+str(i)+"};")
    for p,n in pts:
        c="Coral" if p in (57,4633) else "Sea" if p<=2*n else "Stone!76"
        out.append(r"\fill["+c+f"] ({x(p):.4f},{y(n/p):.4f}) circle (1.35pt);")
    out+= [r"\node[anchor=west,text=Ink] at (2.21,4.12) {\bfseries 57};",
           r"\draw[Coral] (11.51,3.59)--(11.99,4.15) node[right,text=Ink]{\bfseries 4,633};",
           r"\end{tikzpicture}\end{center}"]
    return "\n".join(out)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    style=(HERE/"book-style.tex").read_text().replace("Back to part \\SectionNo","Contents")
    (work/"book-style.tex").write_text(style)
    items,links=[],[]
    for i,name in enumerate(NAMES,1):
        title,src=note(NOTES/(name+".md"),work,True)
        code="0"+str(i)
        dest=address(name)
        links.append(r"\ArticleLine{"+code+"}{"+dest+"}{"+raw(title)+"}")
        content=src.read_text()
        # The short edition includes only internal links to its three notes.
        def ref(m):
            if m[1] in {"note-"+address(n) for n in NAMES}:
                return r"\hyperlink{"+m[1]+"}"
            return ""
        content=re.sub(r"\\hyperlink\{(note-[a-z0-9-]+?)(?:--[^}]*)?\}",ref,content)
        content=re.sub(r"\\href\{[^}]*\}","",content)
        items+=[r"\NoteOpen{"+code+"}{"+dest+"}{"+raw(title)+"}",content,
                r"\NoteEnd{"+raw(name)+".md}"]
    base=INTRO.replace("%LINKS%","\n".join(links)).replace("%CHART%",chart())
    (work/"periods.tex").write_text(base+"\n".join(items+[r"\end{document}"]))
    for _ in range(2):
        subprocess.run(["xelatex","-interaction=nonstopmode","-halt-on-error",
                        "-no-shell-escape","periods.tex"],cwd=work,check=True)


if __name__=="__main__":
    main()
