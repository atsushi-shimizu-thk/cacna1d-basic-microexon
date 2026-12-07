#!/usr/bin/env python3
# @kind: tool  table of the HyPhy rerun (LRT, P, omega of the single "Rate Distributions" class, K) from the 4 JSON files
"""Reads results/<mode>/hyphy/CACNA1D.{aBSREL_FG,aBSREL_CONF,BUSTED,RELAX}.json and writes hyphy_table.tsv / .md.
Checks per file: 15 sequences; 2,302 codons (real run) or 300 (--dry); the tested branches are exactly the intended
terminal branches. omega = the class(es) in "Rate Distributions" (not "Baseline MG94xREV omega ratio"; both are written).
Also records, from each HyPhy log, the HyPhy program version line and any "Deleted N zero-length internal branches"
line, and the tree HyPhy reports as its input (so that the topology actually analysed is on file)."""
import os, sys, json, re, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C

WANT = {"aBSREL_FG": (["echidna_sb", "platypus"], "test"),
        "aBSREL_CONF": (["beaver", "shrew", "starnose_mole"], "test"),
        "BUSTED": (["echidna_sb", "platypus"], "test")}
try:
    NREP = int(open(C.out("hyphy", "relax_n_replicates.txt")).read().strip())
except Exception:      # noqa: BLE001
    NREP = 0
for _i in range(1, NREP + 1):
    WANT["RELAX_r%02d" % _i] = (["echidna_sb"], "Test")
SITES = 300 if C.DRY else 2302


def fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return "%.6g" % x
    return str(x)


def main():
    ok = 0; fail = 0; rows = []; notes = []; relax = []
    hv = ""
    try:
        hv = open(C.out("hyphy", "hyphy_version.txt")).read().strip().split("\t", 1)[1]
    except Exception:      # noqa: BLE001
        notes.append("hyphy_version.txt missing")
    tol = {}
    try:
        for i, ln in enumerate(open(C.out("hyphy", "numerical_tolerance.tsv"))):
            f = ln.rstrip("\n").split("\t")
            if i and len(f) >= 3:
                tol[f[0]] = (f[1], f[2])
    except Exception:      # noqa: BLE001
        notes.append("numerical_tolerance.tsv missing")
    for name, (tips, lab) in WANT.items():
        p = C.out("hyphy", "CACNA1D.%s.json" % name)
        try:
            j = json.load(open(p))
            nseq = j["input"]["number of sequences"]; nsite = j["input"]["number of sites"]
            tested = sorted(k for k, v in j["tested"]["0"].items() if v == lab)
            if nseq != 15 or nsite != SITES or tested != tips:
                raise ValueError("input check: sequences=%r sites=%r (want 15, %d); tested=%r (want %r)"
                                 % (nseq, nsite, SITES, tested, tips))
            av = j["analysis"].get("version"); ba = j["branch attributes"]["0"]; tr = j.get("test results", {})
            tree_used = j["input"]["trees"]["0"]
            log = os.path.join(C.HERE, "logs", "hyphy_%s.%s.log" % (name, C.MODE))
            deleted = ""
            if os.path.exists(log):
                m = re.search(r"Deleted \d+ zero-length internal branches[^\n]*", open(log, errors="replace").read())
                deleted = m.group(0) if m else "none reported"
            if name.startswith("aBSREL"):
                for b in tips:
                    a = ba[b]
                    rd = a.get("Rate Distributions")
                    rows.append([name, b, fmt(a.get("LRT")), fmt(a.get("Uncorrected P-value")), fmt(a.get("Corrected P-value")),
                                 "; ".join("omega=%s (weight %s)" % (fmt(float(o)), fmt(float(w))) for o, w in rd),
                                 fmt(a.get("Rate classes")), fmt(a.get("Baseline MG94xREV omega ratio")), "",
                                 str(nseq), str(nsite), str(av)])
                    if a.get("LRT") is None or a.get("Corrected P-value") is None or not rd:
                        raise ValueError("%s: tested branch %s has no LRT / P / rate distribution" % (name, b))
            elif name == "BUSTED":
                if tr.get("LRT") is None or tr.get("p-value") is None:
                    raise ValueError("BUSTED: no LRT / p-value")
                rows.append([name, "+".join(tips), fmt(tr["LRT"]), fmt(tr["p-value"]), "", "", "", "", "",
                             str(nseq), str(nsite), str(av)])
            else:
                k = tr.get("relaxation or intensification parameter")
                la = j["fits"]["RELAX alternative"]["Log Likelihood"]; ln0 = j["fits"]["RELAX null"]["Log Likelihood"]
                if tr.get("LRT") is None or tr.get("p-value") is None or k is None or la is None or ln0 is None:
                    raise ValueError("RELAX: no LRT / p-value / K / log-likelihoods")
                relax.append({"run": name, "K": float(k), "LRT": float(tr["LRT"]), "P": float(tr["p-value"]),
                              "alt": float(la), "null": float(ln0), "md5": C.md5(p), "codons": nsite, "ver": av,
                              "tol": tol.get(name, ("?", "?"))[0]})
            if name not in tol:
                raise ValueError("%s: no line in numerical_tolerance.tsv (step 20 did not finish this analysis)" % name)
            notes.append("%s: md5(json)=%s; ENV=TOLERATE_NUMERICAL_ERRORS=1 used: %s (%s); %s; tree as read by HyPhy: %s"
                         % (name, C.md5(p), tol[name][0], tol[name][1], deleted, tree_used))
            ok += 1; print("  OK   %s" % name)
        except Exception as e:      # noqa: BLE001
            fail += 1; print("  FAIL %s: %r" % (name, e))
    # ---- RELAX replicates (README rule 11): the run with the highest log-likelihood of the alternative model is reported
    best = None; rsum = ""
    if NREP == 0:
        fail += 1; print("  FAIL relax_n_replicates.txt missing (step 20 did not reach RELAX)")
    elif len(relax) != NREP:
        fail += 1; print("  FAIL RELAX: %d of %d replicates readable" % (len(relax), NREP))
    if relax:
        best = max(relax, key=lambda d: d["alt"])
        bnull = max(d["null"] for d in relax)
        lrt_bb = 2.0 * (best["alt"] - bnull)
        p_bb = math.erfc(math.sqrt(max(lrt_bb, 0.0) / 2.0))          # chi-square, 1 d.f.
        nsig = sum(d["P"] < 0.05 for d in relax); nrel = sum(d["K"] < 1 for d in relax)
        with open(C.out("relax_replicates.tsv"), "w") as w:
            w.write("run\tK\tLRT\tP\tlogL_alternative\tlogL_null\treported\tENV_TOLERATE_used\tmd5_json\n")
            for d in relax:
                w.write("%s\t%.6g\t%.6g\t%.6g\t%.6f\t%.6f\t%s\t%s\t%s\n" % (d["run"], d["K"], d["LRT"], d["P"], d["alt"], d["null"],
                        "yes" if d is best else "no", d["tol"], d["md5"]))
        rows.append(["RELAX (run reported: %s = highest logL of the alternative model among %d runs)" % (best["run"], len(relax)),
                     "echidna_sb (test) vs all other branches (reference)", fmt(best["LRT"]), fmt(best["P"]), "", "", "", "",
                     fmt(best["K"]), "15", str(best["codons"]), str(best["ver"])])
        rsum = ("RELAX over %d runs: K %.3g to %.3g; LRT %.4g to %.4g; P %.3g to %.3g; P < 0.05 in %d of %d; K < 1 in %d of %d; "
                "logL(alternative) %.3f to %.3f; logL(null) %.3f to %.3f; LRT from the best alternative and the best null "
                "over all runs = %.4g (P = %.3g, chi-square 1 d.f.)"
                % (len(relax), min(d["K"] for d in relax), max(d["K"] for d in relax), min(d["LRT"] for d in relax),
                   max(d["LRT"] for d in relax), min(d["P"] for d in relax), max(d["P"] for d in relax), nsig, len(relax),
                   nrel, len(relax), min(d["alt"] for d in relax), max(d["alt"] for d in relax),
                   min(d["null"] for d in relax), max(d["null"] for d in relax), lrt_bb, p_bb))
        notes.append(rsum); print("  " + rsum)
        for d in relax:
            print("  %s K=%.4g LRT=%.4g P=%.4g logL_alt=%.3f logL_null=%.3f%s" % (d["run"], d["K"], d["LRT"], d["P"], d["alt"], d["null"],
                                                                               "  <- reported" if d is best else ""))
    head = ["test", "branch(es)", "LRT", "P (uncorrected; BUSTED/RELAX: P)", "P (corrected, aBSREL)",
            "Rate Distributions (omega, weight)", "rate classes", "Baseline MG94xREV omega ratio", "K (RELAX)",
            "sequences", "codons", "analysis version (JSON)"]
    with open(C.out("hyphy_table.tsv"), "w") as w:
        w.write("\t".join(head) + "\n")
        for r in rows:
            w.write("\t".join(r) + "\n")
    with open(C.out("hyphy_table.md"), "w") as w:
        w.write("# HyPhy rerun (%s) - 15 taxa, fixed species topology\n\n" % ("DRY: codons 1-300 only, NOT results" if C.DRY else "real run"))
        w.write("HyPhy program: %s\n\n" % hv)
        w.write("| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n")
        for r in rows:
            w.write("| " + " | ".join(r) + " |\n")
        w.write("\n" + "\n".join("- " + n for n in notes) + "\n")
    for r in rows:
        print("  " + " | ".join(r[:9]))
    for k in sorted(tol):
        print("  numerical self-check %s: ENV used=%s; %s" % (k, tol[k][0], tol[k][1]))
    sys.exit(C.guard_summary("30_hyphy_table", run=ok, fail=fail))


if __name__ == "__main__":
    main()
