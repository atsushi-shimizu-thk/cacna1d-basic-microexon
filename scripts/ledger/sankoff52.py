#!/usr/bin/env python3
# @kind: tool
"""Ancestral states on the 52-taxon panel by Sankoff parsimony (manuscript §2.6, §2.9, §5.9).

Inputs : data/ledger/ledger52.tsv and the fixed panel topology data/ledger/tree52.nwk
         (the same tree file read by branch_opportunity.py).
Codings (run separately):
  net charge  - recomputed from the decapeptide (K,R = +1; D,E = -1) and checked against the
                ledger `net` column; states -2..+5. Run under two cost models:
                ORDERED   (a change of one unit costs one step: cost = |a - b|)
                UNORDERED (any change costs one step: cost = 0/1)
  position 5  - the residue at position 5, unordered (0/1), states = residues observed.
Reported per node: the set of most-parsimonious reconstruction (MPR) states, i.e. every state
s for which the minimum tree length with the node fixed at s equals the overall minimum
(downpass + uppass). Tree length = minimum total cost.
Also checked: the net-charge sets do not change when the state range is narrowed to the
observed range (-1..+4); both are reported.

--selftest : Sankoff against exhaustive enumeration of all internal-node assignments on small
             trees (both cost models, several tip configurations), one hand-worked case, and
             the leaf-set and net-column guards. Exits non-zero on any failure.
Output: results/ledger/sankoff52.json and sankoff52.txt (the node table under both costs).
"""
import csv, os, sys, json, argparse, itertools, random
from collections import OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import LEDGER52, result, read_tree52

POS = {"K": 1, "R": 1}
NEG = {"D": -1, "E": -1}
NET_STATES = list(range(-2, 6))
KEY_NODES = ["Gnathostomata", "Osteichthyes", "Actinopterygii", "Sarcopterygii", "Tetrapoda",
             "Amniota", "Mammalia", "Theria", "Marsupialia", "Placentalia", "Cetacea",
             "Odontoceti", "Delphinoidea", "Delphinidae"]


def charge_of(seq):
    return sum(POS.get(c, 0) + NEG.get(c, 0) for c in seq)


def ordered(a, b):
    return abs(a - b)


def unordered(a, b):
    return 0 if a == b else 1


# ------------------------------------------------------------------ tree
class Node:
    __slots__ = ("name", "children", "parent", "f", "h")

    def __init__(self, name=""):
        self.name = name; self.children = []; self.parent = None; self.f = None; self.h = None

    @property
    def is_leaf(self):
        return not self.children


def parse_newick(s):
    s = "".join(x.strip() for x in s.split("\n"))
    if s.endswith(";"): s = s[:-1]
    pos = [0]

    def parse_node():
        node = Node()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                child = parse_node(); child.parent = node; node.children.append(child)
                if s[pos[0]] == ",": pos[0] += 1; continue
                if s[pos[0]] == ")": pos[0] += 1; break
                raise ValueError("newick: unexpected %r at %d" % (s[pos[0]], pos[0]))
        start = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in ",()":
            pos[0] += 1
        node.name = s[start:pos[0]].strip()
        return node

    root = parse_node()
    if pos[0] != len(s):
        raise ValueError("newick: trailing input at %d" % pos[0])
    return root


def walk(node):
    yield node
    for c in node.children:
        yield from walk(c)


def leaf_species(name):
    """Tree leaves use '_' for the space in the ledger species name."""
    return name.replace("_", " ")


# ------------------------------------------------------------------ Sankoff
def sankoff(root, states, cost, tipstates):
    """tipstates: {leaf name: state}. Returns (tree length, {node name: sorted MPR states})."""
    INF = float("inf")
    nodes = list(walk(root))
    for node in reversed(nodes):                                   # downpass
        if node.is_leaf:
            if node.name not in tipstates:
                raise KeyError("leaf not in data: %r" % node.name)
            obs = tipstates[node.name]
            node.f = {s: (0 if s == obs else INF) for s in states}
        else:
            node.f = {s: sum(min(cost(s, t) + c.f[t] for t in states) for c in node.children)
                      for s in states}
    root.h = {s: 0 for s in states}                                # uppass
    for node in nodes:
        for c in node.children:
            sibs = [x for x in node.children if x is not c]
            c.h = {}
            for s in states:
                c.h[s] = min(node.h[t] + cost(t, s) +
                             sum(min(cost(t, r) + u.f[r] for r in states) for u in sibs)
                             for t in states)
    length = min(root.f.values())
    out = OrderedDict()
    for node in nodes:
        tot = {s: node.f[s] + node.h[s] for s in states}
        m = min(tot.values())
        out[node.name] = sorted(s for s in states if tot[s] == m)
    return length, out


def brute_force(root, states, cost, tipstates):
    """Exhaustive enumeration of internal-node states (small trees only)."""
    nodes = list(walk(root)); internal = [n for n in nodes if not n.is_leaf]
    best = None; per = {n.name: {} for n in internal}
    for combo in itertools.product(states, repeat=len(internal)):
        st = dict(zip([n.name for n in internal], combo))
        st.update({n.name: tipstates[n.name] for n in nodes if n.is_leaf})
        L = sum(cost(st[n.parent.name], st[n.name]) for n in nodes if n.parent is not None)
        best = L if best is None or L < best else best
        for n in internal:
            s = st[n.name]
            if s not in per[n.name] or L < per[n.name][s]: per[n.name][s] = L
    return best, {k: sorted(s for s, v in d.items() if v == best) for k, d in per.items()}


# ------------------------------------------------------------------ data
def load_rows(path):
    with open(path, encoding="utf-8") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r.get("species")]


def guard(rows, root):
    """Leaf set must equal the ledger species; ledger net must equal the recomputed charge."""
    leaves = {leaf_species(n.name) for n in walk(root) if n.is_leaf}
    sp = {r["species"] for r in rows}
    bad_net = [(r["species"], r["insert"], r["net"]) for r in rows
               if charge_of(r["insert"]) != int(r["net"].replace("+", ""))]
    return sorted(leaves - sp), sorted(sp - leaves), bad_net


def analyse(rows, newick):
    net = {r["species"]: charge_of(r["insert"]) for r in rows}
    p5 = {r["species"]: r["pos5"] for r in rows}

    def tips(root, d):
        return {n.name: d[leaf_species(n.name)] for n in walk(root) if n.is_leaf}

    res = OrderedDict()
    for label, cost in (("ordered", ordered), ("unordered", unordered)):
        root = parse_newick(newick)
        L, mpr = sankoff(root, NET_STATES, cost, tips(root, net))
        root = parse_newick(newick)
        L2, mpr2 = sankoff(root, list(range(min(net.values()), max(net.values()) + 1)), cost,
                           tips(root, net))
        res[label] = {"cost": "|a-b|" if label == "ordered" else "0/1",
                      "states": [NET_STATES[0], NET_STATES[-1]], "tree_length": L,
                      "key_nodes": OrderedDict((k, mpr[k]) for k in KEY_NODES),
                      "all_internal_nodes": OrderedDict((k, v) for k, v in mpr.items()
                                                        if k and not k.replace("_", " ") in net),
                      "same_with_observed_state_range": (L2 == L and mpr2 == mpr),
                      "observed_state_range": [min(net.values()), max(net.values())]}
    # position 5
    root = parse_newick(newick)
    states5 = sorted(set(p5.values()))
    L5, m5 = sankoff(root, states5, unordered, tips(root, p5))
    theria = [n for n in walk(root) if n.name == "Theria"][0]
    in_theria = {n.name for n in walk(theria)}
    outside = [n.name for n in walk(root) if not n.is_leaf and n.name not in in_theria]
    changes = []
    for n in walk(root):
        if n.parent is None or n.is_leaf: continue
        a, b = m5[n.parent.name], m5[n.name]
        if len(a) == 1 and len(b) == 1 and a != b:
            changes.append({"branch_to": n.name, "from": a[0], "to": b[0]})
    tip_changes = []
    for n in walk(root):
        if n.is_leaf and len(m5[n.parent.name]) == 1 and p5[leaf_species(n.name)] != m5[n.parent.name][0]:
            tip_changes.append({"tip": leaf_species(n.name), "from": m5[n.parent.name][0],
                                "to": p5[leaf_species(n.name)]})
    pos5 = OrderedDict([
        ("cost", "0/1"), ("states", states5), ("tree_length", L5),
        ("key_nodes", OrderedDict((k, m5[k]) for k in KEY_NODES)),
        ("internal_nodes_outside_Theria_all_K", all(m5[k] == ["K"] for k in outside)),
        ("n_internal_nodes_outside_Theria", len(outside)),
        ("internal_node_changes", changes),
        ("tip_changes", tip_changes)])
    return res, pos5


def table_text(res, pos5):
    def f(v):
        return "{" + ",".join(("%+d" % x if isinstance(x, int) and x else str(x)) for x in v) + "}"
    lines = ["Sankoff reconstruction, 52 taxa (data/ledger/ledger52.tsv, data/ledger/tree52.nwk)",
             "%-16s %-14s %-14s %s" % ("node", "net ordered", "net unordered", "position 5")]
    for k in KEY_NODES:
        lines.append("%-16s %-14s %-14s %s" % (k, f(res["ordered"]["key_nodes"][k]),
                                                f(res["unordered"]["key_nodes"][k]),
                                                f(pos5["key_nodes"][k])))
    lines.append("%-16s %-14s %-14s %s" % ("tree length", res["ordered"]["tree_length"],
                                            res["unordered"]["tree_length"], pos5["tree_length"]))
    lines.append("position 5 changes on internal branches: " +
                 "; ".join("%s %s->%s" % (c["branch_to"], c["from"], c["to"])
                           for c in pos5["internal_node_changes"]))
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------ self-test
def selftest():
    fails = []
    # (1) hand-worked case: ((A,B)X,C)R with A=0, B=0, C=3
    t = "((A,B)X,C)R;"
    L, m = sankoff(parse_newick(t), NET_STATES, ordered, {"A": 0, "B": 0, "C": 3})
    if (L, m["X"], m["R"]) != (3, [0], [0, 1, 2, 3]):
        fails.append("hand case ordered: got %r %r %r" % (L, m["X"], m["R"]))
    L, m = sankoff(parse_newick(t), NET_STATES, unordered, {"A": 0, "B": 0, "C": 3})
    if (L, m["X"], m["R"]) != (1, [0], [0, 3]):
        fails.append("hand case unordered: got %r %r %r" % (L, m["X"], m["R"]))
    # (2) Sankoff vs exhaustive enumeration
    trees = ["((A,B)X,(C,(D,E)Z)Y)R;", "(((A,B)X,C)Y,(D,E)Z)R;", "((A,(B,C)X)Y,D,E)R;"]
    rnd = random.Random(20260929); n = 0
    small = list(range(-2, 4))
    for tr in trees:
        for _ in range(12):
            tips = {k: rnd.choice(small) for k in "ABCDE"}
            for cost in (ordered, unordered):
                a = sankoff(parse_newick(tr), small, cost, tips)
                b = brute_force(parse_newick(tr), small, cost, tips)
                bm = {k: v for k, v in a[1].items() if k in b[1]}
                n += 1
                if a[0] != b[0] or bm != b[1]:
                    fails.append("sankoff != exhaustive on %s %r %s" % (tr, tips, cost.__name__))
    # (3) guards: a renamed leaf and a corrupted net value must be caught
    rows = load_rows(LEDGER52); nw = read_tree52()
    if guard(rows, parse_newick(nw.replace("Bos_taurus", "Bos_taurusX")))[0] == []:
        fails.append("renamed leaf not caught")
    bad = [dict(r) for r in rows]; bad[0]["net"] = "+9"
    if not guard(bad, parse_newick(nw))[2]:
        fails.append("corrupted net not caught")
    for f_ in fails: print("SELFTEST FAIL:", f_, file=sys.stderr)
    print("GUARD_SUMMARY stage=sankoff52_selftest exhaustive_cases=%d hand_cases=2 guard_cases=2 fail=%d"
          % (n, len(fails)))
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    rows = load_rows(LEDGER52); nw = read_tree52()
    only_tree, only_ledger, bad_net = guard(rows, parse_newick(nw))
    if only_tree or only_ledger or bad_net or not rows:
        print("FAIL tree-only=%r ledger-only=%r net-mismatch=%r" % (only_tree, only_ledger, bad_net),
              file=sys.stderr)
        print("GUARD_SUMMARY stage=sankoff52 taxa=%d fail=1" % len(rows)); sys.exit(1)
    res, pos5 = analyse(rows, nw)
    out = OrderedDict([("taxa", len(rows)), ("net_recomputed_mismatches", 0),
                       ("net", res), ("pos5", pos5)])
    with open(result("sankoff52.json"), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
    txt = table_text(res, pos5)
    with open(result("sankoff52.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt)
    sys.stdout.write(txt)
    ok = all(res[c]["same_with_observed_state_range"] for c in res)
    print("GUARD_SUMMARY stage=sankoff52 taxa=%d length_ordered=%d length_unordered=%d length_pos5=%d "
          "state_range_insensitive=%s fail=%d -> sankoff52.json"
          % (len(rows), res["ordered"]["tree_length"], res["unordered"]["tree_length"],
             pos5["tree_length"], ok, 0 if ok else 1))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
