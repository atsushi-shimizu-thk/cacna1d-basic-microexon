#!/usr/bin/env python3
# @kind: tool
"""Enumerate the branches "on which charge could have been regained" (manuscript §4, item 1)
by the branch-counting rules of Methods §5.10.

§5.10 rules
  Opportunity : the state at the start of the branch (parent node) must be reconstructed.
                Only branches whose parent is neutral (net <= 0) are candidates.
  Resolution  : a clade uniform for a state is counted once, at its most inclusive node
                (the five Delphinidae are one branch).
  Sampling    : a branch must carry at least one sequenced genome (all branches here do).
  Reversal    : taxa classified differently by the two codings (position 5 / net charge)
                enter neither count and are reported. Implemented here: the Reversal taxa are
                derived from the ledger (position 5 is K  XOR  net > 0), pruned from the tree,
                and the branches are enumerated on the remaining taxa.

States are Fitch parsimony with two states (charged = net > 0 / neutral = net <= 0).
Ambiguous nodes are read both ways ("neutral" and "charged").
The as-coded count (Reversal not applied, all taxa) is kept in the output only as the
diagnostic field `diagnostic_as_coded_no_reversal`, so the effect of the rule is traceable.
The tree is read from data/ledger/tree52.nwk (shared with sankoff52.py).
--panel 46|50|52 applies the same code to the earlier panels.
Output: results/ledger/branch_opportunity_panel<N>.json
"""
import csv, os, sys, json, argparse, re

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import LEDGER52, result, read_tree52

NEWICK = read_tree52()   # fixed panel topology (data/ledger/tree52.nwk)

# Taxa dropped for each panel (regression test against earlier panels)
PANEL_DROP={
 52:[],
 50:["Sarcophilus_harrisii","Monodelphis_domestica"],
 46:["Sarcophilus_harrisii","Monodelphis_domestica","Sminthopsis_crassicaudata",
     "Vombatus_ursinus","Xenopus_laevis","Xenopus_tropicalis"],
}

class Node:
    __slots__=("name","children","parent","st")
    def __init__(s,name=""): s.name=name; s.children=[]; s.parent=None; s.st=None
    @property
    def leaf(s): return not s.children

def parse(t):
    t=re.sub(r"\s+","",t).rstrip(";"); i=[0]
    def node():
        n=Node()
        if t[i[0]]=="(":
            i[0]+=1
            while True:
                c=node(); c.parent=n; n.children.append(c)
                if t[i[0]]==",": i[0]+=1; continue
                if t[i[0]]==")": i[0]+=1; break
                raise ValueError(t[i[0]:i[0]+20])
        j=i[0]
        while i[0]<len(t) and t[i[0]] not in ",()": i[0]+=1
        n.name=t[j:i[0]].strip()
        return n
    while t[i[0]] in " \n\t": i[0]+=1
    r=node()
    return r

def leaves(n):
    return [n] if n.leaf else [x for c in n.children for x in leaves(c)]

def prune(n, drop):
    if n.leaf: return None if n.name in drop else n
    kids=[k for k in (prune(c,drop) for c in n.children) if k]
    if not kids: return None
    if len(kids)==1:
        kids[0].parent=n.parent; return kids[0]
    n.children=kids
    for k in kids: k.parent=n
    return n

def fitch(n, tip):
    if n.leaf:
        n.st={tip[n.name]}; return n.st
    sets=[fitch(c,tip) for c in n.children]
    inter=set.intersection(*sets)
    n.st = inter if inter else set.union(*sets)
    return n.st

def assign(n, parent_state=None):
    """Assign states top-down. Ambiguous nodes are left as sets."""
    if parent_state is not None and parent_state in n.st and len(n.st)>1:
        n.st={parent_state}
    for c in n.children:
        assign(c, next(iter(n.st)) if len(n.st)==1 else None)

def uniform(n, state):
    return all(s.st=={state} for s in [n]+ [x for c in n.children for x in walk(c)])

def walk(n):
    yield n
    for c in n.children:
        yield from walk(c)

def enumerate_branches(root, ambiguous_as):
    """ambiguous_as: read ambiguous nodes as 'neutral' or as 'charged'."""
    def st(n):
        if len(n.st)==1: return next(iter(n.st))
        return ambiguous_as
    opp=[]; gains=[]
    def rec(n):
        # the branch leading to n is an opportunity branch only when n's parent is neutral
        p=n.parent
        if p is not None and st(p)=="neutral":
            sub=[x for x in walk(n)]
            if all(st(x)=="neutral" for x in sub):
                opp.append(n.name or "+".join(l.name for l in leaves(n))); return
            if st(n)=="charged":
                # charge regained on this branch; if the clade below is uniform, stop at one branch
                if all(st(x)=="charged" for x in sub):
                    gains.append(n.name or "+".join(l.name for l in leaves(n))); return
        for c in n.children: rec(c)
    rec(root)
    return opp, gains

def enumerate_branches_v2(root, ambiguous_as):
    """Revised §5.10 rule (pre-registered later for the Lipotes/Platanista extension).
    NOT called by main(); kept verbatim for the record. The panel-52 output does not use it.

    The single change: when a regain is followed by a reversal, the regain branch is counted
    and the reversal branch is counted separately. (With the current rule a regain branch
    whose subtree is not uniformly charged is counted nowhere.)

    Reversals (`rev`) are counted only below a regain branch, as the pre-registration
    restricts them to "a reversal immediately after a regain". Losses from the ancestral
    state (Theria, Oncorhynchus) are a different class: they are reported in `losses_all`
    for description only and never enter the opp/gain totals.

    Not added (on purpose): new opportunity branches inside a reversed clade.

    Resolution (a uniform clade is counted once at its most inclusive node) applies in
    the same way to the three classes opp / gain / rev.
    """
    def st(n):
        if len(n.st)==1: return next(iter(n.st))
        return ambiguous_as
    def nm(n):
        return n.name or "+".join(l.name for l in leaves(n))
    opp=[]; gains=[]; rev=[]; losses_all=[]
    def rec(n, under_gain=False):
        p=n.parent
        if p is not None:
            ps, ns = st(p), st(n)
            sub=[x for x in walk(n)]
            if ps=="neutral":
                if ns=="neutral":
                    if all(st(x)=="neutral" for x in sub):
                        opp.append(nm(n)); return
                    # not uniform = a regain lies below; this branch is not counted, descend
                else:
                    gains.append(nm(n))                      # always counted (the revision)
                    if all(st(x)=="charged" for x in sub): return
                    under_gain=True                          # reversals below are under a regain
            else:
                if ns=="neutral":
                    losses_all.append(nm(n))                 # descriptive only (not in totals)
                    if under_gain:
                        rev.append(nm(n))
                        if all(st(x)=="neutral" for x in sub): return
                # charged -> charged: no change, descend
        for c in n.children: rec(c, under_gain)
    rec(root)
    return opp, gains, rev, losses_all

def reversal_taxa(rows):
    """§5.10 Reversal: taxa the two codings classify differently.
    Position-5 coding: charged-type = K at position 5. Net coding: charged = net > 0."""
    out=[]
    for r in rows:
        k5 = r["pos5"]=="K"; ch = int(r["net"].replace("+",""))>0
        if k5 != ch:
            out.append({"species":r["species"],"pos5":r["pos5"],"net":int(r["net"].replace("+",""))})
    return sorted(out,key=lambda x:x["species"])

def count(tip, drop):
    """Fitch + enumeration (both readings, rule v1 and v2) on the tree with `drop` pruned."""
    root=parse(NEWICK)
    if drop: root=prune(root,drop)
    lv=[l.name for l in leaves(root)]
    fitch(root,{k:tip[k] for k in lv}); assign(root)
    order={}
    for x in walk(root):
        order.setdefault(x.name or "+".join(l.name for l in leaves(x)),len(order))
    res={}; v2_same=True
    for mode in ("neutral","charged"):
        opp,gains=enumerate_branches(root,mode)
        opp2,gains2,rev2,_=enumerate_branches_v2(root,mode)
        v2_same = v2_same and (opp2==opp and gains2==gains and not rev2)
        res[mode]={"n_opportunity":len(opp),"opportunity":opp,"n_gain":len(gains),"gains":gains,
                   "n_branches":len(opp)+len(gains),
                   "branches":sorted(opp+gains,key=lambda x:order[x])}
    return lv,res,v2_same

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--panel",type=int,default=52); a=ap.parse_args()
    rows=[r for r in csv.DictReader(open(LEDGER52,encoding="utf-8"),delimiter="\t") if r.get("species")]
    drop=set(PANEL_DROP[a.panel])
    rows=[r for r in rows if r["species"].replace(" ","_") not in drop]
    tip={r["species"].replace(" ","_"): ("charged" if int(r["net"].replace("+",""))>0 else "neutral") for r in rows}
    lv_all=[l.name for l in leaves(prune(parse(NEWICK),drop) if drop else parse(NEWICK))]
    miss=[x for x in lv_all if x not in tip]; extra=[x for x in tip if x not in lv_all]
    if miss or extra:
        print("FAIL tree and ledger taxa differ  tree-only=",miss," ledger-only=",extra,file=sys.stderr)
        print("GUARD_SUMMARY stage=branch_opportunity fail=1"); sys.exit(1)
    rev=reversal_taxa(rows)
    rev_ids={x["species"].replace(" ","_") for x in rev}
    lv,res,v2_same=count(tip, drop|rev_ids)
    lv0,res0,v2_same0=count(tip, drop)
    same = res["neutral"]==res["charged"]
    main_=res["neutral"]
    diag0=res0["neutral"]
    out_d={"panel":a.panel,"taxa_in_ledger":len(lv_all),
        "rule":"Methods 5.10 (Opportunity, Resolution, Sampling, Reversal)",
        "reversal_rule":"exclude taxa where (position 5 == K) XOR (net > 0)",
        "reversal_excluded_n":len(rev),"reversal_excluded":rev,
        "taxa_counted":len(lv),
        "n_branches":main_["n_branches"],"branches":main_["branches"],
        "n_opportunity":main_["n_opportunity"],"opportunity":main_["opportunity"],
        "n_regain":main_["n_gain"],"regains":main_["gains"],
        "readings_identical":same,"enumeration_v2_identical":v2_same,
        "detail":res,
        "diagnostic_as_coded_no_reversal":{
            "note":"NOT the manuscript count: Reversal rule not applied (all taxa kept); kept only to trace the effect of the rule",
            "taxa":len(lv0),"n_opportunity":diag0["n_opportunity"],"n_gain":diag0["n_gain"],
            "n_branches":diag0["n_branches"],"gains":diag0["gains"],"branches":diag0["branches"],
            "readings_identical":res0["neutral"]==res0["charged"],"enumeration_v2_identical":v2_same0}}
    txt=json.dumps(out_d,ensure_ascii=False,indent=1)
    out=result("branch_opportunity_panel%d.json"%a.panel)
    with open(out,"w",encoding="utf-8") as fh: fh.write(txt+"\n")
    print("GUARD_SUMMARY stage=branch_opportunity panel=%d taxa=%d reversal_excluded=%d counted=%d "
          "n_branches=%d n_regain=%d readings_identical=%s diagnostic_as_coded=%d+%d fail=%d -> %s"
          %(a.panel,len(lv_all),len(rev),len(lv),main_["n_branches"],main_["n_gain"],same,
            diag0["n_opportunity"],diag0["n_gain"],0 if (lv and same) else 1,os.path.basename(out)))
    if not lv or not same: sys.exit(1)

if __name__=="__main__": main()
