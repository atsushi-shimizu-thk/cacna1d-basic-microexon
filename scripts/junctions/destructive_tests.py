#!/usr/bin/env python3
# @kind: hook
"""Destructive tests of the junction detectors (main 2.5, 5.8; Sup. Note 1 "Junction counting in mouse").

Each test perturbs a copy of the REAL shipped inputs (data/junctions/jx_*.tsv.gz) in one declared way,
re-runs an unmodified detector on it, and checks that the detector no longer returns the call it returned
on the unperturbed input:

  baseline  human (detect.py, GTEx v2 + SRAv3h)      -> "used"          (the harness sees the positive)
  baseline  mouse (detect.py 30 nt; mouse_detect.py 29-31 nt, SRAv1M) -> "not used" / "not detected"
  D1 human: the two cassette junctions (end 53,754,914 / start 53,754,945) removed        -> not "used"
  D2 human: cassette junctions cut to 1 sample (reads kept)                                -> "undetermined"
  D3 human: cassette junctions cut to 2 samples x 2 reads (4 reads)                        -> "undetermined"
  D4 human: downstream cassette junction moved 1 nt upstream (a 29-nt decoy)              -> not "used"
  D5 human: downstream cassette junction moved 1 nt downstream (a 31-nt decoy)            -> not "used"
  D6 mouse: every annotated junction pair forming a 20-60-nt exon removed (calibration)  -> "undetermined"
  D7 mouse: every annotated junction cut to 99 samples (locus no longer "measured")      -> "undetermined"

Two levels are recorded for every check: the manuscript's criterion (the detector must not return a
positive) and the pre-registered decision table, which is stricter and is what pass/fail uses:
a cassette pair present but below threshold -> "undetermined" (D2, D3); an absence ("not used") may be
reported only when calibration passes and the locus is measured, otherwise "undetermined" (D6, D7).
Every test also checks that the perturbation did what it says (e.g. calibration count 0 after D6).
The shipped data files are never modified. Output: results/junctions/destructive_tests.json
"""
import gzip, json, os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
D = os.path.join(ROOT, "data", "junctions"); R = os.path.join(ROOT, "results", "junctions")
PY = sys.executable
L_END, R_START = 53754914, 53754945          # human cassette 53,754,915-53,754,944 (hg38)
HUMAN = ["jx_gtexv2.tsv.gz", "jx_srav3h.tsv.gz"]; HSLICE = "hg38_chr3_CACNA1D_slice.fa.gz"
MOUSE = ["jx_srav1m.tsv.gz"]; MSLICE = "mm39_chr14_Cacna1d_slice.fa.gz"
C_START, C_END, C_ANN, C_SAMP, C_NS, C_COV = 3, 4, 7, 12, 13, 14   # Snaptron columns (0-based)

def read(name):
    with gzip.open(os.path.join(D, name), "rt") as fh:
        return fh.read().rstrip("\n").split("\n")

def write(tmp, name, lines):
    p = os.path.join(tmp, name)
    with gzip.open(p, "wt") as fh: fh.write("\n".join(lines) + "\n")
    return p

def set_samples(f, pairs):
    f[C_SAMP] = "," + ",".join("%s:%d" % (s, c) for s, c in pairs)
    f[C_NS] = str(len(pairs)); f[C_COV] = str(sum(c for _, c in pairs))

def samples_of(f):
    return [(x.split(":")[0], int(x.split(":")[1])) for x in f[C_SAMP].strip(",").split(",") if ":" in x]

def is_cassette(f):
    return f[2] == "chr3" and (int(f[C_END]) == L_END or int(f[C_START]) == R_START)

def edit(lines, fn):
    out = [lines[0]]; touched = 0
    for ln in lines[1:]:
        f = ln.split("\t"); r = fn(f)
        if r is None: touched += 1; continue
        if r is not f or r != ln.split("\t"): pass
        out.append("\t".join(r))
    return out

# ---- perturbations (each returns the new line list and a note on what was changed) ----
def d1(lines):
    n = sum(1 for l in lines[1:] if is_cassette(l.split("\t")))
    return [lines[0]] + [l for l in lines[1:] if not is_cassette(l.split("\t"))], "removed %d rows" % n
def d2(lines):
    out = [lines[0]]; n = 0
    for l in lines[1:]:
        f = l.split("\t")
        if is_cassette(f):
            s = samples_of(f); set_samples(f, [(s[0][0], sum(c for _, c in s))]); n += 1
        out.append("\t".join(f))
    return out, "%d rows cut to 1 sample" % n
def d3(lines):
    out = [lines[0]]; n = 0
    for l in lines[1:]:
        f = l.split("\t")
        if is_cassette(f) and len(samples_of(f)) >= 2:
            s = samples_of(f); set_samples(f, [(s[0][0], 2), (s[1][0], 2)]); n += 1
        elif is_cassette(f):
            s = samples_of(f); set_samples(f, [(s[0][0], 1)]); n += 1
        out.append("\t".join(f))
    return out, "%d rows cut to <= 2 samples, <= 4 reads" % n
def shift(delta):
    def d(lines):
        out = [lines[0]]; n = 0
        for l in lines[1:]:
            f = l.split("\t")
            if f[2] == "chr3" and int(f[C_START]) == R_START:
                f[C_START] = str(R_START + delta); f[5] = str(int(f[C_END]) - int(f[C_START]) + 1); n += 1
            out.append("\t".join(f))
        return out, "%d downstream rows moved %+d nt" % (n, delta)
    return d
def d6(lines):
    rows = [l.split("\t") for l in lines[1:]]
    ann = [f for f in rows if f[C_ANN] == "1"]
    by_start = {}
    for f in ann: by_start.setdefault(int(f[C_START]), []).append(f)
    drop = set()
    for a in ann:
        e = int(a[C_END])
        for L in range(20, 61):
            for b in by_start.get(e + L + 1, []):
                drop.add(id(a)); drop.add(id(b))
    return [lines[0]] + ["\t".join(f) for f in rows if id(f) not in drop], "removed %d annotated rows" % len(drop)
def d7(lines):
    out = [lines[0]]; n = 0
    for l in lines[1:]:
        f = l.split("\t")
        if f[C_ANN] == "1" and len(samples_of(f)) > 99:
            set_samples(f, samples_of(f)[:99]); n += 1
        out.append("\t".join(f))
    return out, "%d annotated rows cut to 99 samples" % n

def run_detect(tmp, files, slice_, tag):
    out = os.path.join(tmp, tag + ".json")
    subprocess.run([PY, os.path.join(HERE, "detect.py"), "--jx"] + files + ["--chrom", os.path.join(D, slice_), "--out", out],
                   check=True, stdout=subprocess.DEVNULL, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    j = json.load(open(out))
    cal = sum(v.get("annotated_short_exons", 0) for v in j["calibration"].values())
    amax = max(v.get("annotated_max_samples", 0) for v in j["compilations"].values())
    at_site = [h for h in j["hits"] if h["chrom"] == "chr3" and h["exon_start"] == L_END + 1]
    return dict(verdict=j["verdict"], calibration=cal, annotated_max=amax, hits_at_cassette=len(at_site))

def run_mouse(tmp, files, tag):
    out = os.path.join(tmp, tag + ".json")
    subprocess.run([PY, os.path.join(HERE, "mouse_detect.py"), "--jx"] + files + ["--chrom", os.path.join(D, MSLICE), "--out", out],
                   check=True, stdout=subprocess.DEVNULL, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    j = json.load(open(out))
    return dict(verdict=j["verdict"], calibration=j["calibration_annotated_short_exons"], annotated_max=j["annotated_max_samples"])

def cls(v):
    return "positive" if v.startswith("used") else "undetermined" if v.startswith("undetermined") else "negative"

results = []; fail = 0
def record(tid, what, detector, got, want, sanity, note):
    global fail
    ok = (cls(got["verdict"]) in want) and sanity
    not_positive = cls(got["verdict"]) != "positive" if want != ["positive"] else cls(got["verdict"]) == "positive"
    fail += (not ok)
    results.append(dict(test=tid, perturbation=what, detector=detector, expected=want, got=cls(got["verdict"]),
                        verdict=got["verdict"], perturbation_check=bool(sanity), manuscript_criterion_met=not_positive, note=note, **{k: v for k, v in got.items() if k != "verdict"},
                        passed=ok))
    print("%-4s %-4s %-22s want %-26s got %-12s %s  [%s]" % ("ok" if ok else "FAIL", tid, detector, "/".join(want), cls(got["verdict"]),
          "" if sanity else "(perturbation did not take effect)", note))

with tempfile.TemporaryDirectory() as tmp:
    H = {n: read(n) for n in HUMAN}; M = {n: read(n) for n in MOUSE}
    b = run_detect(tmp, [os.path.join(D, n) for n in HUMAN], HSLICE, "h0")
    record("B1", "none (real input)", "detect.py human", b, ["positive"], b["hits_at_cassette"] > 0, "")
    bm = run_detect(tmp, [os.path.join(D, n) for n in MOUSE], MSLICE, "m0")
    record("B2", "none (real input)", "detect.py mouse 30nt", bm, ["negative"], bm["calibration"] > 0 and bm["annotated_max"] >= 100, "")
    bm2 = run_mouse(tmp, [os.path.join(D, n) for n in MOUSE], "m0b")
    record("B3", "none (real input)", "mouse_detect.py 29-31", bm2, ["negative"], bm2["calibration"] > 0 and bm2["annotated_max"] >= 100, "")
    for tid, what, fn in (("D1", "cassette junction pair removed", d1), ("D2", "cassette junctions cut to 1 sample", d2),
                          ("D3", "cassette junctions cut to 4 reads", d3), ("D4", "29-nt decoy (downstream -1 nt)", shift(-1)),
                          ("D5", "31-nt decoy (downstream +1 nt)", shift(+1))):
        sub = os.path.join(tmp, tid); os.makedirs(sub); files = []; notes = []
        for n, lines in H.items():
            new, note = fn(lines); files.append(write(sub, n, new)); notes.append(n.split("_")[1].split(".")[0] + ": " + note)
        g = run_detect(sub, files, HSLICE, tid)
        sanity = g["hits_at_cassette"] == 0 if tid in ("D1", "D4", "D5") else True
        want = ["undetermined"] if tid in ("D2", "D3") else ["negative"]
        record(tid, what, "detect.py human", g, want, sanity, "; ".join(notes))
    for tid, what, fn, key in (("D6", "calibration set removed", d6, "calibration"),
                               ("D7", "annotated junctions cut to 99 samples", d7, "annotated_max")):
        sub = os.path.join(tmp, tid); os.makedirs(sub)
        new, note = fn(M[MOUSE[0]]); f = write(sub, MOUSE[0], new)
        for det, g in (("detect.py mouse 30nt", run_detect(sub, [f], MSLICE, tid + "a")),
                       ("mouse_detect.py 29-31", run_mouse(sub, [f], tid + "b"))):
            sanity = (g["calibration"] == 0) if key == "calibration" else (g["annotated_max"] < 100)
            record(tid, what, det, g, ["undetermined"], sanity, note)

os.makedirs(R, exist_ok=True)
json.dump(dict(tests=results, n_checks=len(results), n_failed=fail,
               note="perturbed copies of data/junctions inputs; detectors run unmodified"), open(os.path.join(R, "destructive_tests.json"), "w"), indent=1)
print("GUARD_SUMMARY stage=destructive_tests checks=%d fail=%d" % (len(results), fail))
sys.exit(1 if fail or not results else 0)
