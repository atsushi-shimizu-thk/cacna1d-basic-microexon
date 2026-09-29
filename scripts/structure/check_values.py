#!/usr/bin/env python3
# @kind: hook
"""Check the structure numbers printed in the manuscript (main 2.3, 5.12, Fig. 2 legend; Sup. S4.6)
against results/structure/*.tsv. Standard library only. Non-zero exit on any mismatch."""
import gzip, csv, json, sys
R, D = "results/structure", "data/structure"
IDS = ["7UHF", "7UHG", "8E59", "8E5A"]
ok = fail = 0
def check(label, cond, got):
    global ok, fail
    print(f"{'OK  ' if cond else 'FAIL'} {label}: {got}"); ok += bool(cond); fail += (not cond)
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))

src = {r["pdb_id"]: r for r in tsv(f"{D}/SOURCES.tsv")}
check("four structures retrieved", sorted(src) == sorted(IDS), ", ".join(sorted(src)))
check("7UHF resolution 3.1 A", src["7UHF"]["resolution_A"] == "3.1", src["7UHF"]["resolution_A"])

def ca_resi(pid):
    L = gzip.open(f"{D}/{pid}.cif.gz", "rt").read().split("\n"); i = 0; cols = []
    while not L[i].startswith("_atom_site."): i += 1
    while L[i].startswith("_atom_site."): cols.append(L[i].strip().split(".")[1]); i += 1
    ix = {c: k for k, c in enumerate(cols)}; res = set()
    while i < len(L) and (L[i].startswith("ATOM") or L[i].startswith("HETATM")):
        t = L[i].split(); i += 1
        if t[ix["group_PDB"]] == "ATOM" and t[ix["auth_asym_id"]] == "A" and t[ix["auth_atom_id"]] == "CA" and t[ix["pdbx_PDB_model_num"]] == "1":
            res.add(int(t[ix["auth_seq_id"]]))
    return res
for pid in IDS:
    miss = [r for r in range(1240, 1289) if r not in ca_resi(pid)]
    check(f"{pid} no missing residues 1240-1288", not miss, miss or "none")

S = {}
for r in tsv(f"{R}/sasa.tsv"): S.setdefault((r["pdb_id"], r["method"]), {})[int(r["residue"])] = float(r["sasa_A2"])
p = S[("7UHF", "PyMOL_get_area")]; n = S[("7UHF", "numpy_SR")]
check("SASA K1262 ~190 A2 (2 s.f.)", round(p[1262], -1) == 190, f"PyMOL {p[1262]:.1f}, numpy {n[1262]:.1f}")
check("SASA G1263 ~25 A2 (2 s.f.)", round(p[1263]) == 25 and abs(n[1263] - p[1263]) < 1.0, f"PyMOL {p[1263]:.1f}, numpy {n[1263]:.1f}")
for pid in IDS:
    for m in ("PyMOL_get_area", "numpy_SR"):
        v = S[(pid, m)]
        check(f"{pid} {m}: K1262 largest SASA in 1252-1272", max(v, key=v.get) == 1262, max(v, key=v.get))

ss = {int(k): v for k, v in json.load(open(f"{R}/dssp_7UHF_A.json")).items()}
check("DSSP 7UHF: S2 helix 1231-1259", all(ss[k] == "H" for k in range(1231, 1260)) and ss[1230] != "H" and ss[1260] != "H", "1231-1259 H")
check("DSSP 7UHF: S3 helix 1268-1282", all(ss[k] == "H" for k in range(1268, 1283)) and ss[1267] != "H" and ss[1283] != "H", "1268-1282 H")
check("DSSP 7UHF: connector 1260-1267 not helical", all(ss[k] not in "HGI" for k in range(1260, 1268)), "".join(ss[k] for k in range(1260, 1268)))

# 2.3: the connector's secondary structure is not assigned: the sources disagree
SS = {(r["pdb_id"], r["method"]): r["segments_1225_1290"] for r in tsv(f"{R}/secondary_structure.tsv")}
def helix_in_connector(seg):
    out = set()
    for t in seg.split():
        rng, c = t.split(":"); a, b = map(int, rng.split("-"))
        if c in "HGI": out |= {k for k in range(a, b + 1) if 1261 <= k <= 1266}
    return out
calls = {k: bool(helix_in_connector(v)) for k, v in SS.items()}
check("2.3 connector helix calls disagree across entries/methods (not assigned)", len(set(calls.values())) == 2,
      "%d helical / %d not, of %d entry-method pairs" % (sum(calls.values()), len(calls) - sum(calls.values()), len(calls)))
# 2.3 / 5.12: "exposed to the cytoplasm"; connector 12-18 A on the cytoplasmic side, TM cytoplasmic ends at 11 A
MS = tsv(f"{R}/membrane_side.tsv")
lo = min(-float(r["connector_1260_1267_max_A"]) for r in MS); hi = max(-float(r["connector_1260_1267_min_A"]) for r in MS)
ends = sorted({round(-float(r["tm_cytoplasmic_ends_A"])) for r in MS})
check("2.3 insertion point on the cytoplasmic face (all four entries)", all(float(r["K1262_CA_A"]) < float(r["tm_cytoplasmic_ends_A"]) for r in MS), "K1262 CA beyond the TM cytoplasmic ends")
check("5.12 connector 12-18 A cytoplasmic of the midplane", (round(lo), round(hi)) == (12, 18), "%.1f-%.1f" % (lo, hi))
check("5.12 TM cytoplasmic ends at 11 A", ends == [11], ends)
# Fig. 2 legend: cartoon spans are DSSP on 7UHF; panel a segments are UniProt TM segments
tm = {r["name"]: (int(r["start"]), int(r["end"])) for r in tsv(f"{D}/uniprot_Q01668_tm.tsv")}
check("Fig. 2 legend UniProt IV-S2 1240-1259, IV-S3 1267-1288", (tm["IV-S2"], tm["IV-S3"]) == ((1240, 1259), (1267, 1288)), (tm["IV-S2"], tm["IV-S3"]))
# 2.3 / 5.12 / S4.6: no graft distance is printed; the trials stay in graft_offset.tsv (informational)
G = tsv(f"{R}/graft_offset.tsv")
a = [float(x) for r in G if r["backbone"] == "alpha" for x in (r["downstream_min_A"], r["downstream_max_A"])]
e = [float(x) for r in G if r["backbone"] != "alpha" for x in (r["downstream_min_A"], r["downstream_max_A"])]
print("info graft trials (not quoted in the manuscript): alpha %.1f-%.1f A, non-alpha %.1f-%.1f A, anchor rmsd %.2f-%.2f A"
      % (min(a), max(a), min(e), max(e), min(float(r["upstream_anchor_rmsd_A"]) for r in G), max(float(r["upstream_anchor_rmsd_A"]) for r in G)))
print(f"GUARD_SUMMARY stage=structure_check ok={ok} fail={fail}")
sys.exit(1 if fail or ok == 0 else 0)
