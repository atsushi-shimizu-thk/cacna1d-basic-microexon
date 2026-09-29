#!/usr/bin/env python3
# @kind: tool
"""Collect every manuscript number of the junctions area into results/junctions/numbers.json
and check it against the value printed in the manuscript.

Adds two views that the original steps did not print:
  * calibration as DISTINCT annotated short exons as well as flanking-junction PAIRS
    (one exon can be flanked by several junction pairs; the detectors count pairs);
  * PSI together with the per-side inclusion-junction reads and samples.

The calibration sets are recomputed with the detectors' OWN functions (loaded from detect.py
and mouse_detect.py source with ast, not re-implemented) and cross-checked against the
counts the detectors wrote. Exit status is non-zero if any value differs from the expected
manuscript value or any cross-check fails.
"""
import ast, gzip, json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import jxlib
RES = jxlib.RES; DATA = jxlib.DATA

def load_funcs(script, names, consts=()):
    """Exec only the named top-level functions/assignments of a detector script."""
    tree = ast.parse(open(os.path.join(HERE, script), encoding="utf-8").read())
    keep = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in names: keep.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in consts for t in node.targets):
            keep.append(node)
    ns = {"os": os, "re": re, "gzip": gzip}
    exec(compile(ast.Module(body=keep, type_ignores=[]), script, "exec"), ns)
    return ns

def J(name): return json.load(open(os.path.join(RES, name), encoding="utf-8"))

fails = []; recs = []
def put(key, section, quantity, value, expected, source):
    ok = (value == expected)
    recs.append(dict(id=key, section=section, quantity=quantity, value=value, expected=expected,
                     match=ok, source=source))
    if not ok: fails.append("%s: got %r, expected %r" % (key, value, expected))

hd = J("human_detect.json"); md = J("mouse_detect_30nt.json")
psi = J("psi.json"); m72 = J("mouse_detect_29to31nt.json"); tt = J("tissue_table.json")

# ---- calibration: pairs vs distinct exons (human: detect.py functions)
H = load_funcs("detect.py", {"parse", "find_short_exons"}, consts={"CASSETTE_LEN"})
cal = {}
for comp in ("gtexv2", "srav3h"):
    rows = H["parse"](os.path.join(DATA, "jx_%s.tsv.gz" % comp))
    pairs = [x for x in H["find_short_exons"](rows, 20, 60) if x["ann_known"] and not x["novel"]]
    exons = sorted(set((x["exon_start"], x["exon_end"]) for x in pairs))
    if len(pairs) != hd["calibration"][comp]["annotated_short_exons"]:
        fails.append("cross-check: human %s calibration pairs %d != detector %d" % (comp, len(pairs), hd["calibration"][comp]["annotated_short_exons"]))
    cal[comp] = dict(pairs=len(pairs), exons=len(exons),
                     exon_lengths=sorted(set(e - s + 1 for s, e in exons)),
                     exon_coords=["chr3:%d-%d" % e for e in exons])
M = load_funcs("mouse_detect.py", {"parse", "short_exons"})
rows = M["parse"](os.path.join(DATA, "jx_srav1m.tsv.gz"))
mp = []
for L in range(20, 61):
    mp += [x for x in M["short_exons"](rows, L) if x["ann_known"] and not x["novel"]]
mex = sorted(set((x["exon_start"], x["exon_end"]) for x in mp))
if len(mp) != m72["calibration_annotated_short_exons"]:
    fails.append("cross-check: mouse calibration pairs %d != mouse_detect %d" % (len(mp), m72["calibration_annotated_short_exons"]))
if len(mp) != md["calibration"]["srav1m"]["annotated_short_exons"]:
    fails.append("cross-check: mouse calibration pairs %d != 30-nt detector %d" % (len(mp), md["calibration"]["srav1m"]["annotated_short_exons"]))
cal["srav1m"] = dict(pairs=len(mp), exons=len(mex), exon_lengths=sorted(set(e - s + 1 for s, e in mex)),
                     exon_coords=["chr14:%d-%d" % e for e in mex])

# ---- headline detection (smaller of the two junctions) for the target exon, threshold-passing hits
def target(comp):
    xs = [h for h in hd["hits"] if h["compilation"] == comp and h["exon_start"] == 53754915 and h["exon_end"] == 53754944
          and h["samples"] >= 2 and h["coverage"] >= 5]
    return max(xs, key=lambda h: h["samples"]) if xs else {}
g = target("gtexv2"); s = target("srav3h")
put("gtex_pair_samples", "2.5", "GTEx samples (min over the two junctions)", g.get("samples"), 22, "human_detect.json:hits")
put("gtex_pair_reads", "2.5", "GTEx reads (min over the two junctions)", g.get("coverage"), 24, "human_detect.json:hits")
put("srav3h_pair_samples", "2.5", "SRAv3h samples (min over the two junctions)", s.get("samples"), 152, "human_detect.json:hits")
put("srav3h_pair_reads", "2.5", "SRAv3h reads (min over the two junctions)", s.get("coverage"), 261, "human_detect.json:hits")
put("gtex_consensus_match", "2.5", "GTEx cassette consensus match (/10)", g.get("match_consensus"), 9, "human_detect.json:hits")
gp = psi["compilations"]["gtexv2"]; sp = psi["compilations"]["srav3h"]
put("gtex_up_samples", "2.5", "GTEx upstream-junction samples", gp["incl1_samples"], 26, "psi.json:gtexv2.incl1_samples")
put("gtex_down_samples", "2.5", "GTEx downstream-junction samples", gp["incl2_samples"], 22, "psi.json:gtexv2.incl2_samples")
# ---- Table 2
put("tissue_distinct_samples", "2.5/Table 2", "distinct GTEx samples with >=1 junction", tt["samples_distinct"], 34, "tissue_table.json:samples_distinct")
put("tissue_both_samples", "2.5/Table 2", "samples with both junctions", tt["samples_both_junctions"], 14, "tissue_table.json:samples_both_junctions")
put("tissue_n", "2.5/Table 2/Abstract", "tissues with detection", tt["n_tissues"], 13, "tissue_table.json:n_tissues")
put("tissue_max_rate_pct", "2.5/Abstract/3.x", "maximum detection rate (%)", tt["max_rate_pct"], 2.8, "tissue_table.json:max_rate_pct")
put("tissue_max_tissue", "2.5", "tissue with the maximum rate", tt["max_tissue"], "Brain - Cerebellar Hemisphere", "tissue_table.json:max_tissue")
cb = [r for r in tt["rows"] if r["tissue"] == "Brain - Cerebellum"]
put("tissue_cerebellum_pct", "2.5", "cerebellum detection rate (%)", cb[0]["rate_pct"] if cb else None, 1.75, "tissue_table.json:rows (text rounds to 1.8%)")
# ---- PSI
put("psi_gtex_pct", "2.5/3.x", "PSI GTEx (%)", round(gp["psi"] * 100, 3), 0.064, "psi.json:gtexv2.psi")
put("psi_srav3h_pct", "2.5/3.x", "PSI SRAv3h (%)", round(sp["psi"] * 100, 3), 0.076, "psi.json:srav3h.psi")
put("psi_gtex_incl_reads", "2.5", "GTEx inclusion reads up/down", [gp["incl1_reads"], gp["incl2_reads"]], [26, 24], "psi.json:gtexv2.incl1_reads/incl2_reads")
put("psi_gtex_incl_samples", "2.5", "GTEx inclusion samples up/down", [gp["incl1_samples"], gp["incl2_samples"]], [26, 22], "psi.json:gtexv2.incl1_samples/incl2_samples")
put("psi_gtex_skip", "2.5", "GTEx skipping junctions / reads / samples", [gp["skip_junctions"], gp["skip_reads"], gp["skip_samples"]], [1, 39052, 8982], "psi.json:gtexv2.skip_*")
put("psi_srav3h_incl_reads", "2.5", "SRAv3h inclusion reads up/down", [sp["incl1_reads"], sp["incl2_reads"]], [293, 265], "psi.json:srav3h.incl1_reads/incl2_reads")
put("psi_srav3h_incl_samples", "2.5", "SRAv3h inclusion samples up/down", [sp["incl1_samples"], sp["incl2_samples"]], [168, 156], "psi.json:srav3h.incl1_samples/incl2_samples")
put("psi_srav3h_skip", "2.5", "SRAv3h skipping junctions / reads", [sp["skip_junctions"], sp["skip_reads"]], [3, 368861], "psi.json:srav3h.skip_*")
# ---- human controls
for comp in ("gtexv2", "srav3h"):
    put("human_calib_pairs_" + comp, "2.5/5.8", "human calibration flanking-junction pairs (%s)" % comp, cal[comp]["pairs"], 9, "numbers.json:calibration")
    put("human_calib_exons_" + comp, "2.5/5.8", "human calibration distinct exons (%s)" % comp, cal[comp]["exons"], 7, "numbers.json:calibration")
    put("human_calib_len_range_" + comp, "2.5", "human calibration exon length range (nt)", [min(cal[comp]["exon_lengths"]), max(cal[comp]["exon_lengths"])], [27, 60], "numbers.json:calibration")
put("human_obs_gtex", "2.5", "observability GTEx (max samples of an annotated junction)", hd["compilations"]["gtexv2"]["annotated_max_samples"], 13552, "human_detect.json:compilations.gtexv2.annotated_max_samples")
put("human_obs_srav3h", "2.5", "observability SRAv3h", hd["compilations"]["srav3h"]["annotated_max_samples"], 62665, "human_detect.json:compilations.srav3h.annotated_max_samples")
put("thresholds", "2.5/5.7", "detection thresholds (samples, reads)", [hd["criteria"]["min_samples"], hd["criteria"]["min_coverage"]], [2, 5], "human_detect.json:criteria")
# ---- mouse (SRAv1M only)
put("mouse_obs", "2.7/Sup Note 1", "observability SRAv1M", m72["annotated_max_samples"], 176889, "mouse_detect_29to31nt.json:annotated_max_samples")
put("mouse_calib_pairs", "2.7/Sup Note 1", "mouse calibration flanking-junction pairs", cal["srav1m"]["pairs"], 16, "mouse_detect_29to31nt.json:calibration_annotated_short_exons")
put("mouse_calib_exons", "2.7/Sup Note 1", "mouse calibration distinct exons", cal["srav1m"]["exons"], 10, "numbers.json:calibration")
put("mouse_calib_len_range", "2.7/Sup Note 1", "mouse calibration exon length range (nt)", [min(cal["srav1m"]["exon_lengths"]), max(cal["srav1m"]["exon_lengths"])], [27, 60], "numbers.json:calibration")
put("mouse_30nt_candidates", "Sup Note 1", "30-nt candidate junction pairs scanned", md["compilations"]["srav1m"]["exon30_candidates"], 4866, "mouse_detect_30nt.json:compilations.srav1m.exon30_candidates")
put("mouse_best_match", "Sup Note 1", "best consensus match among 30-nt candidates (/10)", max((h.get("match_consensus") or 0) for h in md["hits"]), 4, "mouse_detect_30nt.json:hits.match_consensus")
put("mouse_29_31_matched", "2.7/5.7", "sequence-matched (>=8/10) junctions at 29/30/31 nt",
    [m72["per_length"][L]["sequence_matched"] for L in ("29", "30", "31")], [0, 0, 0], "mouse_detect_29to31nt.json:per_length.*.sequence_matched")
put("mouse_29_31_raw", "(not in text)", "threshold-passing pairs at 29/30/31 nt",
    [m72["per_length"][L]["threshold_passing_raw"] for L in ("29", "30", "31")], [23, 21, 17], "mouse_detect_29to31nt.json:per_length.*.threshold_passing_raw")
put("mouse_match_min", "2.7/5.7", "consensus match threshold (/10)", m72["match_min"], 8, "mouse_detect_29to31nt.json:match_min")
put("mouse_compilations", "Table 9/Sup Note 1", "mouse compilations used", m72["compilations"], ["srav1m"], "mouse_detect_29to31nt.json:compilations")

out = dict(numbers=recs, calibration=cal,
           note=("Calibration is counted by the detectors as flanking-junction pairs; distinct exons are the "
                 "unique (start,end) of those pairs. Destructive tests (main 2.5/5.8) are NOT produced here: "
                 "no harness for them survives in this area."),
           fail=len(fails))
json.dump(out, open(os.path.join(RES, "numbers.json"), "w"), indent=1)
for r in recs:
    print("%-4s %-26s %-22s %s" % ("OK" if r["match"] else "DIFF", r["id"], json.dumps(r["value"]), r["section"]))
for f in fails: print("FAIL", f)
print("GUARD_SUMMARY stage=report_numbers run=%d fail=%d" % (len(recs), len(fails)))
sys.exit(1 if fails or not recs else 0)
