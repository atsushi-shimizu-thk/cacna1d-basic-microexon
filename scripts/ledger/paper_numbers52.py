#!/usr/bin/env python3
# @kind: tool
"""Compute, from ledger52.tsv, every ledger-derived number the manuscript states in the text.
Manuscript numbers are taken only from this output (never transcribed by hand).
Output: results/ledger/paper_numbers52.json (the original printed the same JSON to stdout)."""
import csv, os, json, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import LEDGER52, result
rows=[r for r in csv.DictReader(open(LEDGER52,encoding="utf-8"),delimiter="\t") if r.get("species")]
BASIC=set("KR"); ACID=set("DE")
def net(r): return int(r["net"].replace("+",""))
def present(r): return r["er"].startswith("present")   # "present" and "present (validated)"
def absent(r):  return r["er"]=="absent"
def untested(r):return r["er"]=="untested"
N=len(rows)
out={}
out["N_taxa"]=N
out["N_genomes"]=N-1   # Scyliorhinus is a cDNA record
out["pos3_V"]=f'{sum(1 for r in rows if r["pos3"]=="V")}/{N}'
out["pos3_breaks"]=[r["species"] for r in rows if r["pos3"]!="V"]
out["pos6_basic"]=f'{sum(1 for r in rows if r["pos6"] in BASIC)}/{N}'
out["pos6_K"]=sum(1 for r in rows if r["pos6"]=="K")
out["pos6_notK"]=[(r["species"],r["pos6"]) for r in rows if r["pos6"]!="K"]
out["pos8_basic"]=f'{sum(1 for r in rows if r["pos8"] in BASIC)}/{N}'
out["pos8_R"]=sum(1 for r in rows if r["pos8"]=="R")
out["pos8_other"]=[(r["species"],r["pos8"]) for r in rows if r["pos8"]!="R"]
out["pos8_breaks_er"]=[(r["species"],r["pos8"],r["er"]) for r in rows if r["pos8"] not in BASIC]
out["pos3_breaks_er"]=[(r["species"],r["pos3"],r["er"]) for r in rows if r["pos3"]!="V"]
out["net_min"]=min(net(r) for r in rows); out["net_max"]=max(net(r) for r in rows)
out["net_le0"]=f'{sum(1 for r in rows if net(r)<=0)}/{N}'
out["net_le0_n"]=sum(1 for r in rows if net(r)<=0)
out["acceptor_intact"]=sum(1 for r in rows if r["splice"]=="ok")
out["acceptor_broken"]=[r["species"] for r in rows if r["splice"]=="broken"]
out["pos8_basic_among_intact"]=f'{sum(1 for r in rows if r["splice"]=="ok" and r["pos8"] in BASIC)}/{sum(1 for r in rows if r["splice"]=="ok")}'
# 2x2 (organ status x net > 0 / net <= 0)
def cell(pred,sign): return sum(1 for r in rows if pred(r) and ((net(r)>0) if sign else (net(r)<=0)))
out["2x2"]={"present":[cell(present,True),cell(present,False)],
            "absent":[cell(absent,True),cell(absent,False)],
            "untested":[cell(untested,True),cell(untested,False)]}
out["present_n"]=sum(1 for r in rows if present(r))
out["absent_n"]=sum(1 for r in rows if absent(r))
out["untested_n"]=sum(1 for r in rows if untested(r))
out["present_list"]=[(r["species"],r["net"]) for r in rows if present(r)]
out["lower_left"]=[(r["species"],r["net"]) for r in rows if absent(r) and net(r)>0]
out["evidence_class"]={}
for r in rows:
    if present(r): out["evidence_class"].setdefault(r["er_evidence"] or "organ",[]).append(r["species"])
out["evidence_counts"]={k:len(v) for k,v in out["evidence_class"].items()}
out["pos5_nonplacental_K"]=None
# pos5: count non-therian taxa (order <= Tachyglossus)
idx={r["species"]:int(r["order"]) for r in rows}
mono=idx["Tachyglossus aculeatus"]
nonth=[r for r in rows if int(r["order"])<=mono]
out["pos5_K_outside_theria"]=f'{sum(1 for r in nonth if r["pos5"]=="K")}/{len(nonth)}'
out["pos5_outside_theria_nonK"]=[(r["species"],r["pos5"]) for r in nonth if r["pos5"]!="K"]
ther=[r for r in rows if int(r["order"])>mono]
out["theria_n"]=len(ther)
out["theria_pos5"]={}
for r in ther: out["theria_pos5"].setdefault(r["pos5"],[]).append(r["species"])
out["theria_pos5_counts"]={k:len(v) for k,v in out["theria_pos5"].items()}
out["marsupials"]=[(r["species"],r["insert"],r["net"],r["pos5"]) for r in rows if "Marsupialia" in r["clade"]]
out["muroidea_net"]=[(r["species"],r["net"]) for r in rows if r["splice"]=="broken"]
txt=json.dumps(out,ensure_ascii=False,indent=1)
with open(result("paper_numbers52.json"),"w",encoding="utf-8") as fh: fh.write(txt+"\n")
print(f"GUARD_SUMMARY stage=paper_numbers52 taxa={N} keys={len(out)} fail={0 if N>0 else 1} -> paper_numbers52.json")
sys.exit(0 if N>0 else 1)
