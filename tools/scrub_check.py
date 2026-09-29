#!/usr/bin/env python3
# @kind: hook
"""Fail if the repository contains non-ASCII CJK text, absolute user paths or internal markers.
Scans every file (including inside .gz; PNG text chunks; PDF text, not image data) except git-ignored full outputs."""
import gzip, os, re, sys, struct, zlib

def text_of(p, b):
    """Text a reader could see. PNG: only tEXt/iTXt/zTXt chunks (pixel data is not text).
    PDF: the file with every stream removed, plus the decompressed streams that are neither images nor font programs."""
    if p.endswith(".png"):
        out, i = [], 8
        while i + 8 <= len(b):
            ln, typ = struct.unpack(">I4s", b[i:i + 8]); d = b[i + 8:i + 8 + ln]
            if typ in (b"tEXt", b"iTXt"): out.append(d)
            elif typ == b"zTXt": out.append(zlib.decompress(d.split(b"\0", 1)[1][1:]))
            i += 12 + ln
        return b"\n".join(out)
    if p.endswith(".pdf"):
        out = []
        for m in re.finditer(rb"<<(.*?)>>\s*stream\r?\n(.*?)endstream", b, re.S):
            if b"/Image" in m.group(1) or b"/Length1" in m.group(1) or b"/FontFile" in m.group(1): continue  # image data, embedded font programs
            body = m.group(2)
            try: body = zlib.decompress(body) if b"FlateDecode" in m.group(1) else body
            except Exception: pass
            out.append(m.group(1) + b"\n" + body)
        rest = re.sub(rb"stream\r?\n.*?endstream", b"", b, flags=re.S)
        return b"\n".join(out + [rest])
    return gzip.decompress(b) if p.endswith(".gz") else b
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CJK = re.compile(r"[　-鿿＀-￯]")
BAD = re.compile(r"(/Users/|/home/[a-z]|/sessions/|Dropbox|★|UNPUBLISHED)")
hits = 0; n = 0
for r, ds, fs in os.walk(ROOT):
    ds[:] = [d for d in ds if d not in (".git", "__pycache__", "full")]
    for f in fs:
        p = os.path.join(r, f); n += 1
        rel = os.path.relpath(p, ROOT)
        if rel == os.path.join("tools", "scrub_check.py"):
            continue
        if CJK.search(rel):
            print("CJK in file name:", rel); hits += 1
        b = open(p, "rb").read()
        try:
            t = text_of(p, b).decode("utf-8", "ignore")
        except Exception:
            continue
        for rx, label in ((CJK, "CJK"), (BAD, "marker")):
            m = rx.findall(t)
            if m:
                print("%s x%d in %s" % (label, len(m), rel)); hits += 1
print("GUARD_SUMMARY stage=scrub_check files=%d fail=%d" % (n, hits))
sys.exit(1 if hits else 0)
