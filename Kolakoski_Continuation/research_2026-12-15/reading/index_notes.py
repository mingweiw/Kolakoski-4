#!/usr/bin/env python3
"""Validate the research index. Optionally assemble the offline PDF navigator."""
import argparse
import csv
from html import escape
from pathlib import Path
import re
from urllib.parse import unquote

from build_book import address, parts, HERE, NOTES

STATUS = {"theorem": "Proposed theorem", "criterion": "Conditional test",
          "finite": "Finite result", "mixed": "Proof and computation"}


def collect():
    claims = {}
    with (NOTES/"claims.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name = row["source"]
            assert name not in claims and name.endswith(".md")
            assert row["status"] in STATUS
            assert row["result_or_question"].endswith(".")
            for test in row["finite_checks"].split():
                assert test == "-" or (test.endswith(".py") and (NOTES/test).is_file()), test
            claims[name] = row
    table = parts()
    ordered = []
    for part in table:
        for i, stem in enumerate(part["articles"], 1):
            name = stem+".md"
            report = claims[name]
            assert report["part"] == part["part"]
            label = f"{int(part['part']):02d}.{i:02d}"
            report["number"] = label
            report["title"] = (NOTES/name).read_text().splitlines()[0].removeprefix("# ")
            ordered.append(name)
    assert list(claims) == ordered
    links = 0
    for doc in NOTES.glob("*.md"):
        # Exclude coefficient extraction such as [z^j](1-xz) in the proofs.
        for dest in re.findall(r"\]\(([^#):\s]+\.[\w.]+)(?:#[^)]*)?\)", doc.read_text()):
            path = (doc.parent/unquote(dest)).resolve()
            assert path.is_relative_to(NOTES.parent) and path.exists(), (doc.name, dest)
            links += 1
    print(f"Verified {len(claims)} indexed notes, {len(table)} parts and {links} local links")
    return table, claims


def render(table, claims, work):
    aux = (work/"notes.aux").read_text()
    pages = dict(re.findall(r"\\newlabel\{note-([^}]+)\}\{\{\}\{([0-9]+)\}", aux))
    assert set(pages) == {address(name[:-3]) for name in claims}
    pdf = work/"notes.pdf"
    assert pdf.read_bytes()[:5] == b"%PDF-"
    options = []
    sections = []
    previous = 0
    for p in table:
        name = escape(p["title"])
        num = p["part"]
        label = num.zfill(2)
        options.append(f'<option value="{num}">{label} · {name}</option>')
        items = []
        for stem in p["articles"]:
            info = claims[stem+".md"]
            page = int(pages[address(stem)])
            assert page > previous
            previous = page
            status = info["status"]
            checks = [f'<a href="../{script}">{script}</a>'
                      for script in info["finite_checks"].split() if script != "-"]
            extra = ' · '.join(checks)
            if extra:
                extra = '<span class="checks">Check with '+extra+'</span>'
            items.append(f'''<article data-kind="{status}" id="{stem}">
 <div class="tag">{info["number"]}<span class="{status}">{STATUS[status]}</span></div>
 <div><h3><a href="notes.pdf#page={page}">{escape(info["title"])}</a></h3>
 <p>{escape(info["result_or_question"])}</p>
 <div class="files"><a href="../{stem}.md">Source</a>{extra}</div></div>
 <a class="page" href="notes.pdf#page={page}" aria-label="Read page {page}">p. {page} ↗</a>
</article>''')
        sections.append(f'''<section data-part="{num}">
 <h2><span>{label}</span> {name}</h2>
 <p class="intro">{escape(p["description"])}</p>
 {"".join(items)}
</section>''')
    dom = (HERE/"index_template.html").read_text()
    for key, value in {"sections": "\n".join(sections), "count": str(len(claims)),
                       "options": "\n".join(options)}.items():
        token = "@@"+key+"@@"
        assert token in dom
        dom = dom.replace(token, value)
    assert "@@" not in dom
    target = work/"index.html"
    target.write_text(dom)
    print(f"Offline index written to {target}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--book", type=Path, help="Directory with the full notes.pdf and notes.aux")
    args = cli.parse_args()
    entries, results = collect()
    if args.book:
        render(entries, results, args.book.resolve())
