#!/usr/bin/env python3
"""Short reading edition on nearby repeated blocks and key returns."""
import argparse
from pathlib import Path
from make_count import render

NAMES=["triple_returns","triple_spans","triple_extension","key_clusters",
       "periodic_paths","key_packing","key_times"]
INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Repeated blocks},pdfsubject={Bounds on three and four copies of a smooth word}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Repeated blocks}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Repeated blocks}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOFS FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{26}{31}\selectfont How close can equal blocks start?}\par
\vspace{2mm}
{\large The classical word \(K=122112122\ldots\) lists the lengths of its own runs. Look for three copies of one length-\(n\) block. Measure from the first start to the last and allow at most \(50n\) steps.}\par
\vspace{2mm}
\begin{tikzpicture}[x=1cm,y=1cm]
\fill[Light] (0,0) rectangle (16.1,1.8);
\fill[Sea] (0,0) rectangle (.09,1.8);
\node[anchor=west,text width=15.05cm,align=left] at (.34,.90) {%
\textsf{\textbf{The largest length through \(10^{12807}\) is 105,228.}}\enspace
All three copies below occur in \(K\). The upper bound applies to the larger language of all smooth words.};
\end{tikzpicture}\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}One example in \(K\)}\par
{\small The first copy begins at site \(3\,234\,507\,896\,193\,234\), counting from zero.
The chart uses offsets from there, drawn to scale.}\par
\begin{center}
\begin{tikzpicture}[x=1cm,y=1cm,font=\sffamily\footnotesize]
\fill[Light] (0,0) rectangle (15.6,.48);
\draw[Stone,line width=.55pt] (0,.24)--(15.6,.24);
\foreach \x in {0,12.951,15.273} {
  \fill[Sea] (\x,0) rectangle ++(.327,.48);
}
\draw[Stone] (0,0)--(0,-.25);
\node[below right,text=Ink] at (-.1,-.25) {0};
\draw[Stone] (12.951,.48)--(12.951,.73);
\node[above,text=Ink] at (12.951,.73) {4,171,563};
\draw[Stone] (15.273,0)--(15.273,-.25);
\node[below left,text=Ink] at (15.5,-.25) {4,919,783};
\node[anchor=west,text=Stone] at (1.45,.9) {Each green interval contains 105,228 digits.};
\end{tikzpicture}
\end{center}
{\small A derivative lists run lengths and discards exposed singleton runs. Smooth words stay on the digits 1 and 2 under these operations. Three equal blocks have matching histories of run colors. Tracking those histories also limits how often \emph{many} copies can occur.}\par
\vspace{2mm}
{\sffamily\bfseries\color{Sea}Reading guide}\par
{\small Papers 1 and 2 give the method and the original search. Paper 3 extends the cutoff and leaves two intervals of the minimum-span table unresolved. Paper 4 treats four or more copies. Papers 5 to 7 give increasingly strong restrictions on return times.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
%LINKS%
\vspace{1.5mm}
{\small The ordinary half-density question in \(K\) remains open.}\par
\clearpage
"""


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,NAMES,"matches",INTRO)


if __name__=="__main__":
    main()
