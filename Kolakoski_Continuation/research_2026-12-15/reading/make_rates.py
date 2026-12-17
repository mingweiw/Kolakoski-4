#!/usr/bin/env python3
"""Short reading edition on colors, path counts and horizontal ergodicity."""
from argparse import ArgumentParser
from pathlib import Path
from make_count import render
from report_data import phase_chart

INTRO=r"""
\input{book-style.tex}
\hypersetup{pdftitle={Kolakoski | What survives a walk?},pdfsubject={Phase matches and horizontal ergodicity}}
\begin{document}
\color{Ink}
\thispagestyle{empty}
\renewcommand{\SectionNo}{01}
\renewcommand{\SectionHead}{Phases and paths}
\hypertarget{nav}{}\hypertarget{part-01}{}\bookmark[dest=nav,level=0]{What survives a walk?}
{\color{Sea}\Overline{KOLAKOSKI\enskip / \enskip 17 DECEMBER 2026\enskip / \enskip PROOFS FOR REVIEW}}\par
\vspace{3mm}
{\sffamily\bfseries\fontsize{27}{32}\selectfont What survives a walk?}\par
\vspace{2mm}
{\large Two paths can reach different sites and still agree on every color they would see for many more steps. How often does that happen?}\par
A smooth row uses the digits 1 and 2. Its run lengths and every further row of run lengths use these digits too. To go the other way, replace each digit by that many copies of the current color, alternating colors between runs. Choose the initial colors independently and fairly.\par
Start two paths at one digit. For each of \(n\) steps each path flips a fair coin to visit its run start or the site just before it. They share the same rows. At their endpoints compare the next \(n\) colors, always taking run starts for this comparison.\par
\vspace{1mm}
{\sffamily\bfseries\color{Sea}The \(n\)-th root of the probability of matching colors}\par
%CHART%
{\small Only the green curve counts matches at different sites. If its lower limit is at most \(0.7002\), both sampling laws below are horizontally ergodic. A bound of \(0.75785\) suffices for the random walk law alone. The finite observations leave both questions open.}\par
\vspace{1mm}
{\color{Faint}\rule{\linewidth}{.6pt}}\par
%LINKS%
{\small Papers 1 and 2 concern random path sampling. Paper 3 samples a canonical site. Paper 4 derives the tests shown above. The ordinary density of twos in the classical word \(122112122\ldots\) remains open.}\par
"""


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    render(work,["walk_tail","walk_energy","walk_typical","walk_matches"],
           "rates",INTRO.replace("%CHART%",phase_chart()))


if __name__=="__main__":
    main()
