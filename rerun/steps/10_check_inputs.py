#!/usr/bin/env python3
# @kind: hook  input checks for cacna1d_jme2_rerun; any failed check ends non-zero
"""Checks before anything runs (plan v1, step 10):
 1 md5 of the 5 input files = inputs/expected_md5.tsv
 2 alignment: 15 sequences, equal length, multiple of 3; names = leaves of the fixed 15-taxon tree
 3 tree52: 52 leaves = ledger species; bifurcating; 51 internal nodes, all named, names unique
 4 sankoff52.json: 52 taxa; its internal-node names = the internal-node names of tree52.nwk
 5 ledger: net recomputed from the decapeptide = net column; net within -1..+4; position 5 present
 6 the 10 report nodes exist in tree52
 7 labelled trees for HyPhy are written and carry tags on terminal branches only
Also writes the tool versions (HyPhy, R, phytools, ape, Python, numpy, scipy, datasets) to versions.txt.
"""
import os, sys, json, subprocess
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C

ok = 0; fail = 0


def check(name, cond, detail=""):
    global ok, fail
    if cond:
        ok += 1; print("  OK   %s" % name)
    else:
        fail += 1; print("  FAIL %s %s" % (name, detail))


def read_fasta(path):
    recs = []; h = None; buf = []
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            if h is not None:
                recs.append((h, "".join(buf)))
            h = ln[1:].split()[0]; buf = []
        elif ln:
            buf.append(ln)
    if h is not None:
        recs.append((h, "".join(buf)))
    return recs


def sh(cmd):
    try:
        p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
        return p.stdout.decode("utf-8", "replace").strip()
    except Exception as e:      # noqa: BLE001
        return "ERROR %r" % e


def main():
    # 1 md5
    for ln in open(os.path.join(C.INPUTS, "expected_md5.tsv")):
        name, want = ln.rstrip("\n").split("\t")
        got = C.md5(os.path.join(C.INPUTS, name))
        check("md5 %s = %s" % (name, want), got == want, "(got %s)" % got)

    # 2 alignment vs fixed tree
    recs = read_fasta(os.path.join(C.INPUTS, "CACNA1D_NT.hyphy.fna"))
    names = [h for h, _ in recs]; lens = {len(s) for _, s in recs}
    t15 = C.read_fixed15(); leaves15 = [n.name for n in t15.leaves()]
    check("alignment has 15 sequences", len(recs) == 15, "(got %d)" % len(recs))
    check("alignment length is one value and a multiple of 3", len(lens) == 1 and list(lens)[0] % 3 == 0, str(lens))
    check("alignment names = leaves of fixed15.nwk", sorted(names) == sorted(leaves15),
          "only-aln=%r only-tree=%r" % (sorted(set(names) - set(leaves15)), sorted(set(leaves15) - set(names))))
    print("  info alignment: %d seqs x %d nt (%d codons)" % (len(recs), list(lens)[0], list(lens)[0] // 3))

    # 3 tree52 vs ledger
    t52 = C.read_tree52(); rows = C.read_ledger()
    leaves = [n.name for n in t52.leaves()]; internal = [n for n in C.walk(t52) if not n.is_leaf]
    sp = [r["leaf"] for r in rows]
    check("tree52 has 52 leaves", len(leaves) == 52, "(got %d)" % len(leaves))
    check("tree52 leaves = ledger species", sorted(leaves) == sorted(sp),
          "only-tree=%r only-ledger=%r" % (sorted(set(leaves) - set(sp)), sorted(set(sp) - set(leaves))))
    check("tree52 is bifurcating", all(len(n.children) == 2 for n in internal))
    inames = [n.name for n in internal]
    check("tree52 has 51 internal nodes, all named, unique",
          len(internal) == 51 and all(inames) and len(set(inames)) == 51, "(n=%d)" % len(internal))

    # 4 sankoff json made from the same tree
    sk = json.load(open(os.path.join(C.INPUTS, "sankoff52.json")))
    sk_nodes = set(sk["net"]["ordered"]["all_internal_nodes"].keys())
    check("sankoff52.json taxa = 52", sk.get("taxa") == 52)
    check("sankoff52.json internal-node names = tree52 internal-node names", sk_nodes == set(inames),
          "only-json=%r only-tree=%r" % (sorted(sk_nodes - set(inames)), sorted(set(inames) - sk_nodes)))
    check("sankoff52.json position-5 key nodes cover the report nodes or the all-K flag does",
          all((k in sk["pos5"]["key_nodes"]) or sk["pos5"].get("internal_nodes_outside_Theria_all_K") for k in C.REPORT_NODES))

    # 5 ledger values
    POS = {"K": 1, "R": 1}; NEG = {"D": -1, "E": -1}
    bad = [(r["species"], r["insert"], r["net"]) for r in rows
           if sum(POS.get(c, 0) + NEG.get(c, 0) for c in r["insert"]) != r["net_i"]]
    check("ledger net = charge recomputed from the decapeptide (52 rows)", not bad and len(rows) == 52, repr(bad))
    check("ledger net within -1..+4 and all 6 states observed",
          sorted({r["net_i"] for r in rows}) == C.NET_STATES, repr(sorted({r["net_i"] for r in rows})))
    check("ledger pos5 = 5th residue of the decapeptide", all(r["pos5"] == r["insert"][4] for r in rows))
    print("  info position 5: K in %d taxa, not-K in %d" % (sum(r["pos5"] == "K" for r in rows),
                                                             sum(r["pos5"] != "K" for r in rows)))

    # 6 report nodes
    check("the 10 report nodes exist in tree52", all(k in inames for k in C.REPORT_NODES))

    # 7 labelled trees for HyPhy (tags on terminal branches only; topology = fixed15.nwk; no branch lengths)
    sets = {"FG": (["platypus", "echidna_sb"], "Foreground"),
            "CONF": (["beaver", "shrew", "starnose_mole"], "Foreground"),
            "RELAX": (["echidna_sb"], "Test")}
    for key, (tips, tag) in sets.items():
        t = C.read_fixed15()
        for n in C.walk(t):
            if n.is_leaf and n.name in tips:
                n.tag = tag
        nw = C.to_newick(t, lengths=False, tags=True) + ";"
        p = C.out("hyphy", "labeled", "CACNA1D.%s.nwk" % key)
        if not (os.path.exists(p) and open(p).read() == nw + "\n"):      # unchanged file is left alone (its mtime is an input of step 20)
            open(p, "w").write(nw + "\n")
        back = C.parse_newick(nw.replace("{%s}" % tag, ""))
        tagged = sorted(x.split("{")[0].split("(")[-1].split(",")[-1] for x in nw.split("}")[:-1])
        check("labelled tree %s: %d tags, all on the intended tips" % (key, len(tips)),
              nw.count("{%s}" % tag) == len(tips) and tagged == sorted(tips)
              and ("){" not in nw) and sorted(n.name for n in back.leaves()) == sorted(leaves15), nw)
        print("  info %s: %s" % (key, nw))

    # versions (the 2026-11-19 gap: tool versions were not recorded in August)
    ver = [("hyphy", sh('"$(bash lib/hyphy_bin.sh)" --version')),
           ("R", sh("Rscript -e 'cat(R.version.string)'")),
           ("phytools", sh("Rscript -e 'cat(as.character(packageVersion(\"phytools\")))'")),
           ("ape", sh("Rscript -e 'cat(as.character(packageVersion(\"ape\")))'")),
           ("python", sys.version.split()[0]),
           ("numpy/scipy", sh("%s -c 'import numpy,scipy;print(numpy.__version__,scipy.__version__)'" % sys.executable)),
           ("datasets", sh("datasets --version")),
           ("uname", sh("uname -srm"))]
    with open(C.out("versions.txt"), "w") as w:
        for k, v in ver:
            w.write("%s\t%s\n" % (k, v.replace("\n", " | "))); print("  info version %s: %s" % (k, v.replace("\n", " | ")))
    sys.exit(C.guard_summary("10_check_inputs", run=ok, fail=fail))


if __name__ == "__main__":
    main()
