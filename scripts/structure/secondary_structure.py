#!/usr/bin/env python3
# @kind: tool
"""Secondary structure of the IVS2-S3 region (1225-1290, chain A) in the four deposited structures.

Primary assignment: DSSP (mkdssp). If mkdssp is on PATH the four .dssp files are regenerated and the
parsed assignment is compared with the stored one (the files carry a run date, so bytes are not compared).
Otherwise the stored results/structure/dssp/<ID>.dssp are parsed.
Secondary, for comparison: PyMOL `dss` (only if pymol is importable; otherwise the stored table is kept).
Also writes the deposited (author) annotation read from _struct_conf.
Outputs: results/structure/secondary_structure.tsv, results/structure/dssp_7UHF_A.json
"""
import os, sys, json, gzip, shutil, subprocess, tempfile
IDS = ["7UHF", "7UHG", "8E59", "8E5A"]
LO, HI = 1225, 1290
D, R = "data/structure", "results/structure"
os.makedirs(f"{R}/dssp", exist_ok=True)

def dssp_parse(text, chain="A"):
    L = text.split("\n"); i = [k for k, l in enumerate(L) if l.startswith("  #  RESIDUE")][0]; d = {}
    for l in L[i + 1:]:
        if len(l) < 17 or l[13] == "!" or l[11] != chain:
            continue
        d[int(l[5:10])] = l[16] if l[16] != " " else "-"
    return d

def runs(d, lo=LO, hi=HI):
    ks = [k for k in sorted(d) if lo <= k <= hi]; out = []; s = p = ks[0]; c = d[s]
    for k in ks[1:] + [None]:
        if k is None or d[k] != c or k != p + 1:
            out.append(f"{s}-{p}:{c}")
            if k is None: break
            s = k; c = d[k]
        p = k
    return " ".join(out)

def deposited(path, chain="A"):
    import shlex
    L = gzip.open(path, "rt").read().split("\n"); i = 0; d = {k: "-" for k in range(LO, HI + 1)}
    while i < len(L):
        if L[i].startswith("loop_") and L[i + 1].startswith("_struct_conf."):
            j = i + 1; cols = []
            while L[j].startswith("_struct_conf."):
                cols.append(L[j].strip().split(".")[1]); j += 1
            ix = {c: k for k, c in enumerate(cols)}
            while j < len(L) and not L[j].startswith("#"):
                t = shlex.split(L[j]); j += 1
                if t[ix["beg_auth_asym_id"]] != chain: continue
                b, e = int(t[ix["beg_auth_seq_id"]]), int(t[ix["end_auth_seq_id"]])
                for k in range(max(b, LO), min(e, HI) + 1):
                    d[k] = "H" if t[ix["conf_type_id"]].startswith("HELX") else "T"
            break
        i += 1
    return d

rows = []; fail = 0
have_dssp = shutil.which("mkdssp") is not None
for pid in IDS:
    stored = f"{R}/dssp/{pid}.dssp"
    if have_dssp:
        with tempfile.TemporaryDirectory() as td:
            cif = f"{td}/{pid}.cif"
            open(cif, "w").write(gzip.open(f"{D}/{pid}.cif.gz", "rt").read())
            subprocess.run(["mkdssp", "--output-format", "dssp", cif, f"{td}/{pid}.dssp"],
                           check=True, stderr=subprocess.DEVNULL)
            new = open(f"{td}/{pid}.dssp").read()
        if os.path.exists(stored):
            same = dssp_parse(new) == dssp_parse(open(stored).read())
            print(f"{pid} mkdssp rerun vs stored: {'identical assignment' if same else 'DIFFERENT'}")
            fail += (not same)
        else:
            open(stored, "w").write(new)
    d = dssp_parse(open(stored).read())
    rows.append((pid, "DSSP", runs(d)))
    if pid == "7UHF":
        json.dump({str(k): v for k, v in sorted(d.items())}, open(f"{R}/dssp_7UHF_A.json", "w"), indent=0)
    rows.append((pid, "deposited_struct_conf", runs(deposited(f"{D}/{pid}.cif.gz"))))

try:
    import pymol; pymol.finish_launching(["pymol", "-cq"]); from pymol import cmd
    for pid in IDS:
        cmd.reinitialize(); cmd.load(f"{D}/{pid}.cif.gz", "m"); cmd.dss("m")
        d = {}; cmd.iterate(f"m and chain A and name CA and resi {LO}-{HI}", "d[int(resi)]=ss or '-'", space={"d": d})
        rows.append((pid, "PyMOL_dss", runs(d)))
    print("PyMOL dss: recomputed")
except ImportError:
    old = [l.rstrip("\n").split("\t") for l in open(f"{R}/secondary_structure.tsv")][1:]
    rows += [tuple(r) for r in old if r[1] == "PyMOL_dss"]
    print("PyMOL dss: pymol not installed; stored rows kept")

rows.sort(key=lambda r: (IDS.index(r[0]), r[1]))
with open(f"{R}/secondary_structure.tsv", "w") as fh:
    fh.write("pdb_id\tmethod\tsegments_1225_1290\n")
    for r in rows: fh.write("\t".join(r) + "\n")
for r in rows: print("\t".join(r))
print(f"GUARD_SUMMARY stage=structure_ss run={len(IDS)} fail={fail} mkdssp={'yes' if have_dssp else 'no'}")
sys.exit(1 if fail else 0)
