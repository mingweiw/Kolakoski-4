#!/usr/bin/env python3
"""Render the self-contained word explorer, without network dependencies."""
from base64 import b64encode
from hashlib import sha256
from pathlib import Path
import argparse

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"data"/"word_index_long.bin"
DIGEST = "57ea7b2ac4f8c72c25b2212ad1959d13adaeda435b4842713e730036a67ad196"


def render():
    raw = SOURCE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    template = (HERE/"explorer_template.html").read_text(encoding="utf-8")
    scripts = {"WORKER": "explorer_worker.js", "CONTROLS": "explorer_ui.js"}
    for mark, path in scripts.items():
        source = (HERE/path).read_text(encoding="utf-8")
        assert "</script" not in source.lower()
        template = template.replace("@@"+mark+"@@", source)
    assert template.count("@@BINARY@@") == template.count("@@DIGEST@@") == 1
    html = template.replace("@@DIGEST@@", DIGEST).replace("@@BINARY@@", b64encode(raw).decode())
    assert "@@" not in html and "http:" not in html and "https:" not in html
    return html.encode("utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=HERE/"explorer.html")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    page = render()
    if args.check:
        assert args.out.read_bytes() == page
    else:
        args.out.write_bytes(page)
    print(args.out.name, len(page), "bytes", sha256(page).hexdigest())
