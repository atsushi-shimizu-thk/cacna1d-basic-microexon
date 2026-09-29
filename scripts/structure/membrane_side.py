#!/usr/bin/env python3
# @kind: tool
"""Which face of the membrane the insertion point is on (main 2.3 "exposed to the cytoplasm").

Membrane normal: the 24 UniProt Q01668 transmembrane segments (data/structure/uniprot_Q01668_tm.tsv), each
oriented cytoplasm -> extracellular by its topology sign and averaged (the same normal as Figure 2).
Midplane: halfway between the mean position of the cytoplasmic ends and of the extracellular ends of the
segments (CA of the first/last four residues). Reported: signed distance from the midplane (negative =
cytoplasmic side) of the segment ends, of K1262 (CA, NZ), G1263 (CA), and the S2-S3 connector 1260-1267 (CA).
numpy only. Output: results/structure/membrane_side.tsv
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import cif
IDS = ["7UHF", "7UHG", "8E59", "8E5A"]; D, R = "data/structure", "results/structure"
tm = [l.split("\t") for l in open(f"{D}/uniprot_Q01668_tm.tsv").read().strip().split("\n")[1:]]
rows = []
for pid in IDS:
    atoms, _ = cif.read(f"{D}/{pid}.cif.gz"); c = cif.ca(atoms)
    nz = [np.array(a["xyz"]) for a in atoms if a["chain"] == "A" and a["resi"] == 1262 and a["atom"] == "NZ"]
    v = np.zeros(3); cyt = []; ext = []
    for b, e, _, sg in tm:
        b, e, sg = int(b), int(e), int(sg)
        p0 = [c[r] for r in range(b, b + 4) if r in c]; p1 = [c[r] for r in range(e - 3, e + 1) if r in c]
        if not p0 or not p1: continue
        p0, p1 = np.mean(p0, 0), np.mean(p1, 0); v += sg * (p1 - p0) / np.linalg.norm(p1 - p0)
        cyt.append(p0 if sg == 1 else p1); ext.append(p1 if sg == 1 else p0)
    n = v / np.linalg.norm(v)
    zc = np.array([x @ n for x in cyt]); ze = np.array([x @ n for x in ext]); mid = (zc.mean() + ze.mean()) / 2
    con = [c[r] @ n - mid for r in range(1260, 1268)]
    rows.append((pid, len(cyt), zc.mean() - mid, ze.mean() - mid, c[1262] @ n - mid,
                 (nz[0] @ n - mid) if nz else float("nan"), c[1263] @ n - mid, min(con), max(con)))
hdr = ["pdb_id", "tm_segments_used", "tm_cytoplasmic_ends_A", "tm_extracellular_ends_A", "K1262_CA_A", "K1262_NZ_A",
       "G1263_CA_A", "connector_1260_1267_min_A", "connector_1260_1267_max_A"]
with open(f"{R}/membrane_side.tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows: fh.write("\t".join([r[0], str(r[1])] + ["%.1f" % x for x in r[2:]]) + "\n")
for r in rows:
    print("%s  TM ends: cytoplasmic %.1f / extracellular %+.1f A;  K1262 CA %.1f NZ %.1f;  connector %.1f..%.1f  (negative = cytoplasmic side)"
          % (r[0], r[2], r[3], r[4], r[5], r[7], r[8]))
# pass = the whole connector and both K1262 atoms lie beyond the mean cytoplasmic end of the TM segments
ok = all(r[8] < r[2] and r[4] < r[2] and r[5] < r[2] for r in rows)
print("GUARD_SUMMARY stage=structure_membrane_side run=%d fail=%d" % (len(rows), 0 if ok else 1))
sys.exit(0 if ok else 1)
