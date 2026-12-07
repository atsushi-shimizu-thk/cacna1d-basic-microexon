#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Shared helpers for the scripted figures.
#   COL / BASIC_COL / ACID_COL : the single colour dictionary used by every generator.
#   marker() / chevron() / cross() : symbols drawn as <circle>/<path> instead of font glyphs
#     (glyphs can drop out when a PNG/PDF renderer substitutes fonts).
#   twidth() / rich() / wrap() : text advance widths from the measured table in fig_metrics.py,
#     used to lay out mixed text+shape lines and to word-wrap captions.
#   er_class() / ledger_counts() : every number printed in a figure is counted from the ledger here.

COL = {"R": "#0b3ea8", "K": "#4a86e8", "D": "#d05a9e", "E": "#a3106a"}
BASIC_COL = COL["R"]
ACID_COL  = COL["E"]

def marker(kind, cx, cy, color, r=4.6):
    """Markers drawn as shapes: full (filled), half (outline + left half filled), open (outline).
    No font glyphs are used."""
    cx = round(float(cx), 2); cy = round(float(cy), 2)
    if kind == "full":
        return f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{color}"/>'
    if kind == "half":
        return (f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="#ffffff" stroke="{color}" stroke-width="1.4"/>'
                f'<path d="M {cx} {cy-r} A {r} {r} 0 0 0 {cx} {cy+r} Z" fill="{color}"/>')
    if kind == "open":
        return f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="#ffffff" stroke="{color}" stroke-width="1.4"/>'
    raise ValueError("marker kind=%r" % kind)

def chevron(side, cx, cy, color, h=9.0, w=3.4, sw=1.2):
    """Left/right angle bracket drawn as a <path> (no glyph). side = 'L' or 'R'."""
    cx = round(float(cx), 2); cy = round(float(cy), 2); half = h / 2.0
    if side == "L":
        d = f"M {cx+w} {cy-half} L {cx-w} {cy} L {cx+w} {cy+half}"
    elif side == "R":
        d = f"M {cx-w} {cy-half} L {cx+w} {cy} L {cx-w} {cy+half}"
    else:
        raise ValueError(side)
    return (f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{sw}" '
            f'stroke-linecap="round" stroke-linejoin="round"/>')

def cross(cx, cy, color, r=4.4, sw=1.6):
    """Cross mark drawn as a <path> (no glyph)."""
    cx = round(float(cx), 2); cy = round(float(cy), 2)
    return (f'<path d="M {cx-r} {cy-r} L {cx+r} {cy+r} M {cx-r} {cy+r} L {cx+r} {cy-r}" '
            f'fill="none" stroke="{color}" stroke-width="{sw}" stroke-linecap="round"/>')

from fig_metrics import ADV, ADV_BOLD, ADV_MONO, AVG, AVG_MONO

def twidth(s, fs, mono=False, bold=False):
    if mono:  tbl, dflt = ADV_MONO, AVG_MONO
    elif bold: tbl, dflt = ADV_BOLD, AVG
    else:      tbl, dflt = ADV, AVG
    return fs * sum(tbl.get(c, dflt) for c in s)

def rich(x, y, fs, fill, parts, gap=5.0):
    """Lay out text fragments and shapes on one line. Each element of parts is
         ("t", text[, colour])      plain text
         ("b", text[, colour])      bold text
         ("tm", text[, colour])     monospace text
         ("m", kind, colour)        marker shape (full / half / open)
         ("chev", 'L'|'R'[, colour]) angle bracket shape
         ("sp", pixels)             horizontal space
       Returns (list of SVG strings, x at end of line)."""
    import html as _h
    out = []; cur = float(x)
    for p in parts:
        kind = p[0]
        if kind in ("t", "tm", "b", "bm"):
            s = p[1]; c = p[2] if len(p) > 2 else fill
            mono = kind in ("tm", "bm")
            bold = kind in ("b", "bm")
            fam = ' font-family="monospace"' if mono else ""
            fw = ' font-weight="700"' if bold else ""
            xs = ' xml:space="preserve"' if s != s.strip() else ""
            out.append(f'<text x="{round(cur,2)}" y="{y}" font-size="{fs}"{fam}{fw}{xs} fill="{c}">{_h.escape(s)}</text>')
            cur += twidth(s, fs, mono=mono, bold=bold)
        elif kind == "m":
            r = fs * 0.38
            out.append(marker(p[1], cur + r, y - fs * 0.31, p[2], r=round(r, 2)))
            cur += r * 2 + gap
        elif kind == "chev":
            c = p[2] if len(p) > 2 else fill
            out.append(chevron(p[1], cur + 3.4, y - fs * 0.30, c, h=fs * 0.78))
            cur += 6.8 + 2.0
        elif kind == "sp":
            cur += float(p[1])
        else:
            raise ValueError("rich part=%r" % (p,))
    return out, cur

def wrap(text, fs, budget):
    """Word-wrap text to a pixel budget; returns the list of lines."""
    words = text.split(); lines = []; cur = ""
    for w in words:
        cand = (cur + " " + w).strip()
        if cur and twidth(cand, fs) > budget:
            lines.append(cur); cur = w
        else:
            cur = cand
    if cur: lines.append(cur)
    return lines

ER_VALUES = ("present (validated)", "present", "absent", "untested")
def er_class(er):
    """Ledger 'er' column -> present / absent / untested.
    'present (validated)' and 'present' both count as present."""
    if er not in ER_VALUES:
        raise ValueError("unknown er value in ledger: %r" % (er,))
    if er.startswith("present"): return "present"
    if er == "untested":        return "untested"
    return "absent"

def ledger_counts(rows):
    """Counts printed in the figures, computed from the ledger rows (nothing hard-coded)."""
    def net(s): return sum(1 for c in s if c in "KR") - sum(1 for c in s if c in "DE")
    N = len(rows)
    cls = [er_class(r["er"]) for r in rows]
    ev = {}
    for r in rows:
        if er_class(r["er"]) == "present":
            ev[r["er_evidence"]] = ev.get(r["er_evidence"], 0) + 1
    d = {
        "N": N,
        "present": cls.count("present"), "absent": cls.count("absent"),
        "untested": cls.count("untested"),
        "ev_threshold": ev.get("threshold", 0), "ev_physiology": ev.get("physiology", 0),
        "ev_organ": ev.get("organ", 0),
        "net_min": min(net(r["insert"]) for r in rows),
        "net_max": max(net(r["insert"]) for r in rows),
        "n_le0": sum(1 for r in rows if net(r["insert"]) <= 0),
        "pos3_V": sum(1 for r in rows if r["insert"][2] == "V"),
        "pos6_basic": sum(1 for r in rows if r["insert"][5] in "KR"),
        "pos8_basic": sum(1 for r in rows if r["insert"][7] in "KR"),
        "n_broken": sum(1 for r in rows if r["splice"] == "broken"),
    }
    core = lambda r: r["insert"][2] == "V" and r["insert"][5] in "KR" and r["insert"][7] in "KR"
    d["core_ok"] = sum(1 for r in rows if core(r))
    d["core_break"] = [r["species"] for r in rows if not core(r)]
    pres = [r for r in rows if er_class(r["er"]) == "present"]
    d["core_ok_present"] = sum(1 for r in pres if core(r))
    d["present_net_pos"] = sum(1 for r in pres if net(r["insert"]) > 0)
    d["forbidden"] = [r["species"] for r in pres if net(r["insert"]) <= 0]
    assert d["ev_threshold"] + d["ev_physiology"] + d["ev_organ"] == d["present"], \
        "evidence-class counts do not sum to present"
    assert d["present"] + d["absent"] + d["untested"] == N, "present + absent + untested != N"
    return d
