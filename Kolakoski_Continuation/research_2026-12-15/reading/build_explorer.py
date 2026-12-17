#!/usr/bin/env python3
"""Render the self-contained word explorer, without network dependencies."""
from base64 import b64encode
from hashlib import sha256
from pathlib import Path
from struct import pack, unpack_from, Struct
import argparse

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"data"/"word_index_four.bin"
DIGEST = "56954bee0d157318490a914efdf20bf7486b735ebbe18a0d976edec6bc6b2573"


def compact(raw):
    """Use nine bytes per cut in the embedded payload. Preserve the trailer."""
    tag, h, stride, top = unpack_from("<8sIIQ", raw)
    assert (tag, h, stride) == (b"KOLWIDX2", 31, 262144)
    rec = Struct("<IQI")
    enc = Struct("<iBI")
    packed = bytearray()
    codes = {}
    t = x = 0
    p = 24
    while t < top:
        dt, y, phase = rec.unpack_from(raw, p)
        p += rec.size
        key = codes.setdefault(dt, len(codes))
        error = y - x - 287627 * dt
        # The signed 32-bit field holds the residual and five high key bits.
        assert key < 8192 and -(1 << 26) <= error < (1 << 26)
        packed.extend(enc.pack((error << 5) | (key >> 8), key & 255, phase))
        t += dt
        x = y
    assert t == top and raw[p:p+8] == b"KOLWDRV1"
    header = b"KOLWGAP1" + raw[:24] + pack("<II", len(packed)//enc.size, len(codes))
    return header + pack(f"<{len(codes)}I", *codes) + packed + raw[p:]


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
    payload = compact(raw)
    html = template.replace("@@DIGEST@@", sha256(payload).hexdigest())
    html = html.replace("@@BINARY@@", b64encode(payload).decode())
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
