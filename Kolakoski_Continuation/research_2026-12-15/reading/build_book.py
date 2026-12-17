#!/usr/bin/env python3
"""Produce one linked reading edition from parts.tsv. No changes to the notes."""
import argparse
import csv
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
NOTES = HERE.parent


def parts():
    with (HERE/"parts.tsv").open() as f:
        p = list(csv.DictReader(f,delimiter="\t"))
    seen = set()
    for x in p:
        x["articles"]=x["articles"].split()
        for name in x["articles"]:
            assert name not in seen, name
            seen.add(name)
    excluded = {"README","REPRODUCE","REVIEW","GUIDE","SOURCES"}
    assert seen == {f.stem for f in NOTES.glob("*.md")}-excluded
    return p


def raw(text):
    for c in "%&#_":
        text=text.replace(c,"\\"+c)
    return text


def display(m):
    body=m[1].strip()
    body=body.replace("{split}","{aligned}")
    body=re.sub(r"\\tag\{([^{}]*)\}",r"\\qquad\\text{(\\normalfont\1)}",body)
    return "\\ResearchDisplay{"+body+"}"


def address(name):
    return name.replace("_","-")


def convert_table(m):
    body=m[1]
    if body.count("\\\\")>23:
        return "\\begingroup\\small\\setlength{\\tabcolsep}{3pt}\n"+m[0]+"\n\\endgroup"
    body = body.removeprefix("[]")
    body = body.replace("\\endhead","").replace("\\bottomrule\\noalign{}\n\\endlastfoot","")
    body = body.replace("\\endlastfoot","").replace("\\noalign{}","")
    return (r"\begin{center}\small\setlength{\tabcolsep}{5pt}"
            r"\begin{adjustbox}{max width=\linewidth}\begin{tabular}"+body+
            r"\bottomrule\end{tabular}\end{adjustbox}\end{center}")


def note(file,work,refresh=False):
    name=file.stem
    title,_,date,_,body=file.read_text().split("\n",4)
    assert title.startswith("# ") and "December" in date
    cache = work/(name+".tex")
    if not refresh and cache.exists() and cache.stat().st_mtime>max(file.stat().st_mtime,Path(__file__).stat().st_mtime):
        return title[2:],cache
    arg=["pandoc","-f","markdown+gfm_auto_identifiers+tex_math_single_backslash-smart",
         "-t","latex","--wrap=none","--no-highlight","--columns=1024"]
    if "[" in date:
        date,more=date.split(" · ",1)
        body=more+"\n\n"+body
    result=subprocess.run(arg,input=body,text=True,capture_output=True,check=True)
    if result.stderr.strip():
        print(name,result.stderr.strip())
    # Noto Serif in some TeX Live distributions lacks the Unicode minus.
    text=result.stdout.replace("−", r"\ensuremath{-}")
    text=re.sub(r"\\label\{([^{}]*)\}",
                lambda m:r"\hypertarget{note-"+address(name)+"--"+m[1]+"}{}",text)
    text=re.sub(r"\\href\{([a-z0-9_]+)\.md(?:\\?#([^}]*))?\}",
                lambda m:r"\hyperlink{note-"+address(m[1])+("--"+m[2] if m[2] else "")+"}"
                         if m[1] not in ("README","REPRODUCE") else m[0],text)
    text=re.sub(r"\\hyperlink\{[^}]*\}",lambda m:m[0] if "{note-" in m[0] else r"\hyperlink{note-"+address(name)+"}",text)
    text=re.sub(r"(?<!\\)\\\[(.*?)\\\]",display,text,flags=re.S)
    text=re.sub(r"\\begin\{longtable\}(.*?)\\end\{longtable\}",convert_table,text,flags=re.S)
    text=text.replace(r"\subsection{",r"\subsection*{").replace(r"\subsubsection{",r"\subsubsection*{")
    text=text.replace(r"\begin{verbatim}",r"\begin{Verbatim}").replace(r"\end{verbatim}",r"\end{Verbatim}")
    cache.write_text(r"\NoteMeta{"+raw(date)+"}\n"+text.strip()+"\n")
    return title[2:],cache


def document(p,work,refresh=False):
    out = [r"\input{book-style.tex}",r"\begin{document}",r"\Cover",r"\IndexOpen"]
    idx=[]
    chapters=[]
    for row in p:
        a = f"{int(row['part']):02d}"
        title=raw(row["title"])
        idx.append(r"\PartLine{"+a+"}{"+title+"}{"+raw(row["description"])+"}")
        front=[r"\PartOpen{"+a+"}{"+title+"}{"+raw(row["description"])+"}"]
        papers=[]
        for i,name in enumerate(row["articles"],1):
            head,src=note(NOTES/(name+".md"),work,refresh)
            id_=a+f".{i:02d}"
            key=address(name)
            front.append(r"\ArticleLine{"+id_+"}{"+key+"}{"+raw(head)+"}")
            papers.extend([r"\NoteOpen{"+id_+"}{"+key+"}{"+raw(head)+"}",
                           r"\input{"+src.name+"}",r"\NoteEnd{"+raw(name)+".md}"])
        chapters+=front+papers
    files=[work/(name+".tex") for row in p for name in row["articles"]]
    sections=set()
    for src in files:
        sections.update(re.findall(r"\\hypertarget\{(note-[^}]+)\}",src.read_text()))
    for src in files:
        content=src.read_text()
        for target in re.findall(r"\\hyperlink\{(note-[^}]+--[^}]+)\}",content):
            if target not in sections:
                print(src.name,"missing section",target)
                content=content.replace("{"+target+"}","{"+target.split("--",1)[0]+"}")
        if content!=src.read_text():
            src.write_text(content)
    return "\n".join(out+idx+chapters+[r"\end{document}"])+"\n"


def main(args):
    p=parts()
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    if args.parts:
        p=[x for x in p if int(x["part"]) in args.parts]
    (work/"book-style.tex").write_text((HERE/"book-style.tex").read_text())
    (work/"notes.tex").write_text(document(p,work,args.refresh))
    for _ in range(args.runs):
        subprocess.run(["xelatex","-interaction=nonstopmode","-no-shell-escape",
                        "-file-line-error","notes.tex"],cwd=work,check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--parts",nargs="+",type=int)
    p.add_argument("--runs",type=int,default=2)
    p.add_argument("--refresh",action="store_true")
    main(p.parse_args())
