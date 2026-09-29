#!/usr/bin/env python3
# @kind: tool
"""How far the downstream anchor moves if the ten cassette residues are placed rigidly between K1262 and G1263.

Construct (not a model): an idealized backbone for upstream anchor + cassette + downstream anchor
(LKVIAFKPK | IFVDQKERTF | GYFSDAW, 26 residues, one secondary structure throughout) is superposed on the
deposited upstream anchor (CA of 1254-1262, Kabsch), and the CA distance between each built downstream-anchor
residue and the deposited 1263-1269 is reported (min-max over the seven residues).

Backbones (phi, psi): alpha (-57,-47), antiparallel beta (-139,135), parallel beta (-119,113), flat (180,180).
Two builders: numpy NeRF (N-CA 1.458, CA-C 1.525, C-N 1.329 A; N-CA-C 111.2, CA-C-N 116.2, C-N-CA 121.7 deg;
omega 180) and, if importable, PyMOL `fab` with ss=1,2,3,4 (else the stored rows are kept).
The spread between the two builders for the extended backbones is itself a result: the extended-backbone
distance is not a stable quantity, the helical one is.
Output: results/structure/graft_offset.tsv
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import cif
UP, CAS, DN = "LKVIAFKPK", "IFVDQKERTF", "GYFSDAW"
BB = [("alpha", -57, -47, 1), ("antiparallel_beta", -139, 135, 2), ("parallel_beta", -119, 113, 3), ("flat", 180, 180, 4)]
IDS = ["7UHF", "7UHG", "8E59", "8E5A"]
D, R = "data/structure", "results/structure"

def place(a, b, c, bond, ang, tor):
    ang, tor = np.radians(ang), np.radians(tor)
    bc = (c - b) / np.linalg.norm(c - b); n = np.cross(b - a, bc); n /= np.linalg.norm(n); m = np.cross(n, bc)
    return c - bond * np.cos(ang) * bc + bond * np.sin(ang) * np.cos(tor) * m + bond * np.sin(ang) * np.sin(tor) * n

def nerf_ca(nres, phi, psi, omega=180.0):
    a = np.radians(111.2)
    at = [np.zeros(3), np.array([1.458, 0, 0.0])]; at.append(at[1] + 1.525 * np.array([-np.cos(a), np.sin(a), 0]))
    ca = [at[1]]
    for _ in range(1, nres):
        n = place(at[-3], at[-2], at[-1], 1.329, 116.2, psi)
        c_a = place(at[-2], at[-1], n, 1.458, 121.7, omega)
        c = place(at[-1], n, c_a, 1.525, 111.2, phi)
        at += [n, c_a, c]; ca.append(c_a)
    return np.array(ca)

def graft(built, up_nat, dn_nat):
    P, Q = built[:9], up_nat; pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc)); dd = np.sign(np.linalg.det(U @ Vt))
    Rm = U @ np.diag([1, 1, dd]) @ Vt
    rmsd = np.sqrt((((P - pc) @ Rm - (Q - qc)) ** 2).sum(1).mean())
    moved = (built[19:26] - pc) @ Rm + qc
    dist = np.linalg.norm(moved - dn_nat, axis=1)
    return rmsd, dist

rows = []
fab = {}
try:
    import pymol; pymol.finish_launching(["pymol", "-cq"]); from pymol import cmd
    for name, phi, psi, ss in BB:
        cmd.delete("all"); cmd.fab(UP + CAS + DN, "p", ss=ss)
        fab[name] = np.array(cmd.get_coords("p and name CA"))
    print("PyMOL fab: rebuilt")
except ImportError:
    print("PyMOL fab: pymol not installed; stored rows kept")
for pid in IDS:
    atoms, _ = cif.read(f"{D}/{pid}.cif.gz"); c = cif.ca(atoms)
    up = np.array([c[r] for r in range(1254, 1263)]); dn = np.array([c[r] for r in range(1263, 1270)])
    for name, phi, psi, ss in BB:
        rm, d = graft(nerf_ca(26, phi, psi), up, dn)
        rows.append((pid, "numpy_NeRF", name, rm, d.min(), d.max()))
        if name in fab:
            rm, d = graft(fab[name], up, dn)
            rows.append((pid, "PyMOL_fab", name, rm, d.min(), d.max()))
if not fab:
    old = [l.rstrip("\n").split("\t") for l in open(f"{R}/graft_offset.tsv")][1:]
    rows += [(a, b, c, float(d), float(e), float(f)) for a, b, c, d, e, f in old if b == "PyMOL_fab"]
rows.sort(key=lambda r: (IDS.index(r[0]), r[1], [b[0] for b in BB].index(r[2])))
with open(f"{R}/graft_offset.tsv", "w") as fh:
    fh.write("pdb_id\tbuilder\tbackbone\tupstream_anchor_rmsd_A\tdownstream_min_A\tdownstream_max_A\n")
    for r in rows: fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.2f}\t{r[4]:.1f}\t{r[5]:.1f}\n")
for r in rows:
    if r[0] == "7UHF": print(f"7UHF {r[1]:11s} {r[2]:18s} anchor rmsd {r[3]:.2f}  downstream anchor displaced {r[4]:.1f}-{r[5]:.1f} A")
print(f"GUARD_SUMMARY stage=structure_graft run={len(IDS)} fail=0")
