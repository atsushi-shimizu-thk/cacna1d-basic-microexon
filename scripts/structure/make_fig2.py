#!/usr/bin/env python3
# @kind: tool
"""Figure 2 (scripts/structure/make_fig2.py): the insertion point in the deposited human CaV1.3 structure (7UHF).
No coordinates are built or moved; the deposited model is drawn as retrieved.
Cartoon secondary structure = DSSP assignment read from results (not PyMOL dss)."""
import sys, os, json
import pymol; pymol.finish_launching(['pymol', '-cq'])
from pymol import cmd

CIF = "data/structure/7UHF.cif.gz"; DSSP_JSON = "results/structure/dssp_7UHF_A.json"
TM = "data/structure/uniprot_Q01668_tm.tsv"; OUT = sys.argv[1] if len(sys.argv) > 1 else "results/structure"
import numpy as np
os.makedirs(OUT, exist_ok=True)
ss = json.load(open(DSSP_JSON))            # {"1231": "H", ...} chain A, 7UHF
S2, CON, S3 = (1231, 1259), (1260, 1267), (1268, 1282)

cmd.load(CIF, "m")
cmd.remove("hydro or solvent")
cmd.remove("not polymer.protein")
cmd.create("a1", "m and chain A"); cmd.delete("m")
cmd.alter("a1", "ss='L'")
for r, s in ss.items():
    cmd.alter(f"a1 and resi {r}", f"ss='{ 'H' if s in 'HGI' else ('S' if s in 'EB' else 'L') }'")
cmd.rebuild()

def xyz(sel): return np.array(cmd.get_coords(sel))
def unit(v): return v / np.linalg.norm(v)
# membrane normal (cytoplasm -> extracellular) from the 24 UniProt TM segments, signed by topology
nrm = np.zeros(3)
for l in open(TM).read().split("\n")[1:]:
    if not l.strip(): continue
    b, e, _, sg = l.split("\t"); b, e = int(b), int(e)
    p0 = xyz(f"a1 and name CA and resi {b}-{b+3}"); p1 = xyz(f"a1 and name CA and resi {e-3}-{e}")
    if p0 is None or p1 is None: continue
    nrm += int(sg) * unit(p1.mean(0) - p0.mean(0))
nrm = unit(nrm)
def perp(v): return unit(v - v.dot(nrm) * nrm)
def set_rot(x, y, sel, buf):
    z = np.cross(x, y); M = np.stack([x, y, z], 1)
    cmd.zoom(sel, buf); v = list(cmd.get_view()); v[0:9] = list(M.flatten()); cmd.set_view(v); cmd.zoom(sel, buf)
C_all = xyz("a1 and name CA").mean(0)
C_reg = xyz("a1 and name CA and resi 1231-1282").mean(0)
P_k = xyz("a1 and resi 1262 and name NZ")[0]

cmd.bg_color("white")
for k, v in dict(ray_opaque_background=1, antialias=2, cartoon_fancy_helices=1,
                 cartoon_transparency=0, ray_shadow=0, depth_cue=0, orthoscopic=1,
                 spec_reflect=0.2, label_size=28, label_font_id=7, label_color="black",
                 label_outline_color="white", float_labels=1).items():
    cmd.set(k, v)
cmd.set_color("rt_basic", [0.23, 0.45, 0.85]); cmd.set_color("rt_acid", [0.85, 0.20, 0.20])
cmd.set_color("rt_polar", [0.95, 0.95, 0.95]); cmd.set_color("rt_hyd", [0.93, 0.85, 0.70])
cmd.set_color("s2c", [0.35, 0.55, 0.85]); cmd.set_color("s3c", [0.55, 0.80, 0.55])
cmd.set_color("conc", [0.98, 0.60, 0.50]); cmd.set_color("dom4", [0.35, 0.55, 0.85])

def restype(sel):
    cmd.color("rt_hyd", sel)
    cmd.color("rt_polar", f"({sel}) and resn SER+THR+ASN+GLN+CYS+TYR+GLY+HIS+TRP+PRO+MET")
    cmd.color("rt_hyd", f"({sel}) and resn ALA+VAL+LEU+ILE+PHE+MET+PRO+TRP")
    cmd.color("rt_basic", f"({sel}) and resn LYS+ARG+HIS")
    cmd.color("rt_acid", f"({sel}) and resn ASP+GLU")

W, H = 1400, 1200
# ---- panel a: whole alpha1D subunit, domain IV S1-S4 marked
cmd.hide("everything"); cmd.show("cartoon", "a1")
cmd.color("grey80", "a1"); cmd.color("dom4", "a1 and resi 1206-1333")
cmd.show("spheres", "a1 and resi 1262 and name CA"); cmd.set("sphere_scale", 3.0)
cmd.color("magenta", "a1 and resi 1262 and name CA")
set_rot(perp(C_reg - C_all), nrm, "a1", 2)
cmd.png(f"{OUT}/fig2_a.png", width=W, height=H, dpi=300, ray=1)

# ---- panel b: IVS2-S3 region as cartoon
cmd.hide("everything"); cmd.set("sphere_scale", 1.0)
reg = "a1 and resi 1225-1290"
cmd.show("cartoon", reg); cmd.color("grey70", reg)
cmd.color("s2c", f"a1 and resi {S2[0]}-{S2[1]}")
cmd.color("conc", f"a1 and resi {CON[0]}-{CON[1]}")
cmd.color("s3c", f"a1 and resi {S3[0]}-{S3[1]}")
cmd.show("sticks", "a1 and resi 1259-1266 and not name N+C+O")
cmd.set("cartoon_side_chain_helper", 1)
restype("a1 and resi 1259-1266 and not name N+C+O+CA")
cmd.show("spheres", "a1 and resi 1262+1263 and name CA"); cmd.set("sphere_scale", 0.7)
cmd.color("magenta", "a1 and resi 1262 and name CA"); cmd.color("grey30", "a1 and resi 1263 and name CA")
P_ca = xyz("a1 and resi 1262 and name CA")[0]
C_s2 = xyz("a1 and name CA and resi 1231-1259").mean(0); C_s3 = xyz("a1 and name CA and resi 1268-1282").mean(0)
xb = perp(C_s3 - C_s2)            # S2 and S3 side by side in the image plane
if xb.dot(P_k - P_ca) < 0: xb = -xb   # K1262 side chain points to the right
set_rot(xb, nrm, "a1 and resi 1231-1282", 4)
cmd.label("a1 and resi 1262 and name NZ", "'K1262'")
cmd.set("label_position", (2.5, -1.5, 3), "a1 and resi 1262 and name NZ")
cmd.label("a1 and resi 1263 and name CA", "'G1263'")
cmd.set("label_position", (-9, -3.5, 3), "a1 and resi 1263 and name CA")
cmd.pseudoatom("lS2", selection="a1 and resi 1240-1244 and name CA"); cmd.label("lS2", "'S2'")
cmd.pseudoatom("lS3", selection="a1 and resi 1276-1280 and name CA"); cmd.label("lS3", "'S3'")
cmd.hide("nonbonded", "lS2 or lS3"); cmd.hide("spheres", "lS2 or lS3")
cmd.set("label_position", (-6, 0, 3), "lS2"); cmd.set("label_position", (6, 0, 3), "lS3")
cmd.png(f"{OUT}/fig2_b.png", width=W, height=H, dpi=300, ray=1)

# ---- panel c: same view, surface coloured by residue type
cmd.delete("lS2 or lS3"); cmd.label("all", "''")
cmd.hide("everything"); cmd.show("surface", "a1")
cmd.set("surface_quality", 1)
restype("a1"); cmd.color("magenta", "a1 and resi 1262")
cmd.zoom("a1 and resi 1231-1282", 4)
cmd.png(f"{OUT}/fig2_c.png", width=W, height=H, dpi=300, ray=1)

# ---- assemble a | b | c (no caption text inside the figure; the legend is in the manuscript)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams["font.family"] = "DejaVu Sans"; rcParams["pdf.fonttype"] = 42
fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.6))
heads = ["a  CaV1.3 \u03b11D (7UHF), domain IV S1\u2013S4", "b  IVS2\u2013S3 region", "c  same view, surface"]
for ax, k, h in zip(axs, "abc", heads):
    ax.imshow(plt.imread(f"{OUT}/fig2_{k}.png")); ax.set_axis_off()
    ax.set_title(h, loc="left", fontsize=8.5)
plt.subplots_adjust(left=0.01, right=0.99, top=0.92, bottom=0.01, wspace=0.03)
fig.savefig(f"{OUT}/Figure2_insertion_point.pdf", dpi=300, metadata={"CreationDate": None, "ModDate": None})
fig.savefig(f"{OUT}/Figure2_insertion_point.png", dpi=200)
print("wrote", f"{OUT}/Figure2_insertion_point.pdf")
