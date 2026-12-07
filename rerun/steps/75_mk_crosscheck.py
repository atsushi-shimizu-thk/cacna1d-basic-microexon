#!/usr/bin/env python3
# @kind: hook  independent re-computation (numpy/scipy) of the Mk log-likelihood and marginal probabilities
"""For every fit of step 70 (tree x coding x model) the likelihood (Felsenstein pruning, flat root prior) and the
marginal state probabilities at the internal nodes (down-pass x up-pass) are recomputed with the Q matrix that R
fitted (no re-fitting here). Compared: log-likelihood (all fits) and the marginals at the 10 report nodes.
Tolerance 1e-4. A mismatch is a failure of this step and is printed; the R output stays as written.
--selftest: the same code against exhaustive enumeration of all internal-state assignments on small trees
(2 and 3 states, symmetric and asymmetric Q). Runs first on every call; the comparison is skipped if it fails."""
import os, sys, csv, itertools, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C
import numpy as np
from scipy.linalg import expm

TOL = 1e-4


def mk(root, tip, Q, states):
    """Returns (logLik, {node name: posterior vector}) with a flat prior at the root."""
    k = len(states); pi = np.ones(k) / k
    nodes = list(C.walk(root)); P = {}; down = {}; up = {}
    for n in nodes:
        if n.parent is not None:
            P[id(n)] = expm(Q * n.length)
    for n in reversed(nodes):
        if n.is_leaf:
            v = np.zeros(k); v[states.index(tip[n.name])] = 1.0
        else:
            v = np.ones(k)
            for c in n.children:
                v = v * (P[id(c)] @ down[id(c)])
        down[id(n)] = v
    L = float(pi @ down[id(root)])
    up[id(root)] = pi.copy()
    for n in nodes:
        for c in n.children:
            m = up[id(n)].copy()
            for s in n.children:
                if s is not c:
                    m = m * (P[id(s)] @ down[id(s)])
            up[id(c)] = m @ P[id(c)]            # sum_a m[a] * P[a, b]
    post = {}
    for n in nodes:
        if not n.is_leaf:
            v = up[id(n)] * down[id(n)]; post[n.name] = v / v.sum()
    return np.log(L), post


def brute(root, tip, Q, states):
    k = len(states); nodes = list(C.walk(root)); internal = [n for n in nodes if not n.is_leaf]
    P = {id(n): expm(Q * n.length) for n in nodes if n.parent is not None}
    tot = 0.0; per = {n.name: np.zeros(k) for n in internal}
    for combo in itertools.product(range(k), repeat=len(internal)):
        st = {id(n): s for n, s in zip(internal, combo)}
        for n in nodes:
            if n.is_leaf:
                st[id(n)] = states.index(tip[n.name])
        p = 1.0 / k
        for n in nodes:
            if n.parent is not None:
                p *= P[id(n)][st[id(n.parent)], st[id(n)]]
        tot += p
        for n, s in zip(internal, combo):
            per[n.name][s] += p
    return np.log(tot), {a: v / tot for a, v in per.items()}


def selftest():
    rnd = random.Random(20261119); bad = 0; n = 0
    trees = ["((a:0.3,b:0.7)X:0.4,c:1.1)R;", "((a:0.2,b:0.5)X:0.9,(c:0.3,(d:0.6,e:0.1)Z:0.4)Y:0.8)R;",
             "(a:1.5,(b:0.1,(c:2.0,d:0.4)Y:0.1)X:3.0)R;"]
    for nw in trees:
        for k in (2, 3):
            for sym in (True, False):
                for _ in range(4):
                    states = ["s%d" % i for i in range(k)]
                    Q = np.zeros((k, k))
                    for i in range(k):
                        for j in range(k):
                            if i != j:
                                Q[i, j] = rnd.uniform(0.05, 1.5)
                    if sym:
                        Q = (Q + Q.T) / 2
                    for i in range(k):
                        Q[i, i] = -Q[i].sum()
                    root = C.parse_newick(nw)
                    tip = {x.name: rnd.choice(states) for x in root.leaves()}
                    l1, p1 = mk(root, tip, Q, states); l2, p2 = brute(root, tip, Q, states)
                    n += 1
                    if abs(l1 - l2) > 1e-10 or any(np.abs(p1[a] - p2[a]).max() > 1e-10 for a in p2):
                        bad += 1
    print("SELFTEST mk vs exhaustive enumeration: %d cases, %d mismatches" % (n, bad))
    return bad == 0 and n > 0


def main():
    if not selftest():
        print("  FAIL selftest"); sys.exit(C.guard_summary("75_mk_crosscheck", fail=1))
    if "--selftest" in sys.argv:
        sys.exit(0)
    mkdir = C.out("mk", "x")[:-2]
    fits_p = os.path.join(mkdir, "mk_fits.tsv"); marg_p = os.path.join(mkdir, "mk_marginals.tsv")
    if not (os.path.exists(fits_p) and os.path.exists(marg_p)):
        print("  FAIL step 70 output missing"); sys.exit(C.guard_summary("75_mk_crosscheck", fail=1))
    rows = C.read_ledger()
    tipA = {r["leaf"]: ("K" if r["pos5"] == "K" else "notK") for r in rows}
    tipB = {r["leaf"]: C.NET_CODE[r["net_i"]] for r in rows}
    marg = {}
    for r in csv.DictReader(open(marg_p), delimiter="\t"):
        marg[(r["tree"], r["coding"], r["model"], r["node"], r["state"])] = float(r["prob"])
    ok = 0; fail = 0; out_rows = []
    for f in csv.DictReader(open(fits_p), delimiter="\t"):
        key = "%s_%s_%s" % (f["tree"], f["coding"], f["model"])
        qp = os.path.join(mkdir, "mk_Q_%s.tsv" % key)
        lines = [ln.rstrip("\n").split("\t") for ln in open(qp)]
        states = [s.strip() for s in lines[0][1:]]
        Q = np.array([[float(x) for x in ln[1:]] for ln in lines[1:]])
        if [ln[0].strip() for ln in lines[1:]] != states or f["states"].split(";") != states:
            fail += 1; print("  FAIL %s: state order of the Q file is inconsistent" % key); continue
        tree_p = C.out("tree52_timetree.nwk" if f["tree"] == "time" else "tree52_unit.nwk")
        root = C.parse_newick(open(tree_p).read())
        ll, post = mk(root, tipA if f["coding"] == "A" else tipB, Q, states)
        dll = abs(ll - float(f["logLik"])); dmax = 0.0; worst = ""
        for node in C.REPORT_NODES:
            for i, s in enumerate(states):
                d = abs(post[node][i] - marg[(f["tree"], f["coding"], f["model"], node, s)])
                if d > dmax:
                    dmax = d; worst = "%s/%s" % (node, s)
        good = dll <= TOL and dmax <= TOL
        ok += good; fail += (not good)
        out_rows.append([key, f["logLik"], "%.6f" % ll, "%.2e" % dll, "%.2e" % dmax, worst, "match" if good else "MISMATCH"])
        print("  %-8s %-14s logLik R=%s py=%.6f |d|=%.1e ; max |dP| at 10 nodes=%.1e (%s)"
              % ("match" if good else "MISMATCH", key, f["logLik"], ll, dll, dmax, worst))
    with open(os.path.join(mkdir, "mk_crosscheck.tsv"), "w") as w:
        w.write("fit\tlogLik_R\tlogLik_python\tabs_diff_logLik\tmax_abs_diff_marginal_10nodes\tworst_node_state\tverdict\n")
        for r in out_rows:
            w.write("\t".join(r) + "\n")
    sys.exit(C.guard_summary("75_mk_crosscheck", run=ok, fail=fail, extra="tolerance=%g" % TOL))


if __name__ == "__main__":
    main()
