#!/usr/bin/env python3
# @kind: tool
"""Per-residue solvent-accessible surface area (SASA) for residues 1252-1272 of chain A (alpha1D),
computed in the context of every protein chain of the deposited model (model 1, no hydrogens).

Two independent implementations:
  numpy   Shrake-Rupley, probe 1.4 A, 960 golden-spiral points per atom, radii C 1.70 N 1.55 O 1.52 S 1.80
  PyMOL   get_area with dot_solvent=1, dot_density=4 (only if pymol is importable; else stored table kept)
Outputs: results/structure/sasa.tsv
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import cif
IDS = ["7UHF", "7UHG", "8E59", "8E5A"]; LO, HI = 1252, 1272
D, R = "data/structure", "results/structure"
RAD = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}; PROBE = 1.4; NPT = 960

k = np.arange(NPT) + 0.5; phi = np.arccos(1 - 2 * k / NPT); th = np.pi * (1 + 5 ** 0.5) * k
SPH = np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)

def sasa_numpy(atoms):
    xyz = np.array([a["xyz"] for a in atoms]); rad = np.array([RAD.get(a["el"], 1.80) for a in atoms]) + PROBE
    out = {}
    tgt = [i for i, a in enumerate(atoms) if a["chain"] == "A" and LO <= a["resi"] <= HI]
    for i in tgt:
        d = np.linalg.norm(xyz - xyz[i], axis=1); nb = np.where((d < rad + rad[i]) & (d > 0))[0]
        pts = xyz[i] + rad[i] * SPH
        free = np.ones(NPT, bool)
        for j in nb:
            free &= np.sum((pts - xyz[j]) ** 2, axis=1) >= rad[j] ** 2
        out[atoms[i]["resi"]] = out.get(atoms[i]["resi"], 0.0) + 4 * np.pi * rad[i] ** 2 * free.mean()
    return out

rows = []
for pid in IDS:
    atoms, meta = cif.read(f"{D}/{pid}.cif.gz")
    s = sasa_numpy(atoms)
    for r in range(LO, HI + 1):
        rows.append((pid, "numpy_SR", r, s[r]))
try:
    import pymol; pymol.finish_launching(["pymol", "-cq"]); from pymol import cmd
    for pid in IDS:
        cmd.reinitialize(); cmd.load(f"{D}/{pid}.cif.gz", "m")
        cmd.remove("hydro or solvent or not polymer.protein")
        cmd.set("dot_solvent", 1); cmd.set("dot_density", 4); cmd.get_area("m", load_b=1)
        d = {}; cmd.iterate(f"m and chain A and resi {LO}-{HI}", "d[int(resi)]=d.get(int(resi),0)+b", space={"d": d})
        for r in range(LO, HI + 1): rows.append((pid, "PyMOL_get_area", r, d[r]))
    print("PyMOL get_area: recomputed")
except ImportError:
    old = [l.rstrip("\n").split("\t") for l in open(f"{R}/sasa.tsv")][1:]
    rows += [(a, b, int(c), float(e)) for a, b, c, e in old if b == "PyMOL_get_area"]
    print("PyMOL get_area: pymol not installed; stored rows kept")
rows.sort(key=lambda r: (IDS.index(r[0]), r[1], r[2]))
with open(f"{R}/sasa.tsv", "w") as fh:
    fh.write("pdb_id\tmethod\tresidue\tsasa_A2\n")
    for a, b, c, e in rows: fh.write(f"{a}\t{b}\t{c}\t{e:.1f}\n")
for pid in IDS:
    for m in ("numpy_SR", "PyMOL_get_area"):
        v = {c: e for a, b, c, e in rows if a == pid and b == m}
        if v: print(f"{pid} {m:15s} K1262 {v[1262]:6.1f}  G1263 {v[1263]:5.1f}  max in {LO}-{HI} = {max(v, key=v.get)}")
print(f"GUARD_SUMMARY stage=structure_sasa run={len(IDS)} fail=0")
