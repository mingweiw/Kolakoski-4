#!/usr/bin/env python3
"""Short reading edition on uniform recurrence bounds for the smooth language."""
from argparse import ArgumentParser
from pathlib import Path
from make_count import render
from report_data import reach_rows


INTRO = r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | Which words must occur?},pdfsubject={Uniform intervals in smooth rows}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Words in every interval}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{Which words must occur?}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOFS FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont Which words must occur?}\par
\vspace{2mm}
{\large Every interval of \(1\,694\,146\) digits contains all \(30\,266\) smooth words of length 133. This holds even if we change the row or move the starting point.}\par
A smooth row uses the digits 1 and 2, as do its successive rows of run lengths. The classical sequence \(122112122\ldots\) gives its own run lengths, so the interval guarantee applies there. It is an upper bound on the required length.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}Reaching words by expanding runs}\par
Each digit expands into that many copies of a color, with colors alternating. At a run start visit that site or the one before it. The third option allows the site after it too, except on the last step. A key records a digit and the next \(k-1\) colors at successive ordinary run starts.\par
\begin{center}
\begin{tikzpicture}[x=1.10cm,y=.70cm,font=\sffamily\small]
\foreach \i/\d in {0/1,1/1,2/2,3/1,4/1,5/2,6/2,7/1}{
  \fill[Light] (\i+.02,.02) rectangle (\i+.98,.98);
  \node at (\i+.5,.5) {\bfseries \d};
}
\foreach \i in {2,3,5,7}{\draw[Stone,thick] (\i,-.05)--(\i,1.05);}
\draw[Sea,line width=2.1pt] (1,1.38)--(4,1.38);
\draw[Coral,line width=2.1pt] (2,-.38)--(6,-.38);
\node[anchor=west,Sea] at (8.3,1.38) {Padded \(2\)};
\node[anchor=west,Coral] at (8.3,-.38) {Padded \(11\)};
\end{tikzpicture}
\end{center}
{\small The middle columns give the first times every key is reachable from every starting list. The last column gives an interval containing all smooth words of length \(L\), using three moves.}\par
\begin{center}\small
\begin{tabular}{@{}rrrrrr@{}}
\toprule
\(k\)&Two moves&Three moves&\(L\)&Words at \(L\)&Interval\\
\midrule
%ROWS%
\bottomrule
\end{tabular}
\end{center}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
%LINKS%
{\small Paper 1 gives the improved bounds. Paper 2 shows why success at every depth would be equivalent to minimality of the full smooth shift. This infinite assertion remains open.}\par
"""


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    work = p.parse_args().work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    render(work, ["walk_padded", "walk_language", "padded_extrema", "walk_entrance"],
           "reach", INTRO.replace("%ROWS%", reach_rows()))


if __name__ == "__main__":
    main()
