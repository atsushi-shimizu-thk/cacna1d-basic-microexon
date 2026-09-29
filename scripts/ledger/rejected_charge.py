#!/usr/bin/env python3
# @kind: tool
"""Did any rejected candidate locus carry a negative net charge? (manuscript §2.6)

Acceptance of a cassette uses only the anchors and the AG..GT condition; charge is not
part of it. This shows it by measurement rather than by assertion: every in-frame
AG(30 nt)GT window in each taxon's anchored interval (accepted and rejected alike) is
enumerated, and the distribution of net charge (K+R - D-E) is reported.

Input: data/ledger/first_pass_intervals.fa.gz - the one anchored interval per taxon that
the original first-pass scan chose from the window FASTAs (27 of the 28 first-pass taxa
give an interval; see extract_first_pass_intervals.py and first_pass_intervals.tsv).
The window scan below is the original code applied to that interval.
Outputs: results/ledger/rejected_charge.json and rejected_charge.txt.
"""
import re, sys, os, gzip, json, csv
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import data, result, LEDGER52

CODON={};_b='TCAG';_aa='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,c1 in enumerate(_b):
    for j,c2 in enumerate(_b):
        for k,c3 in enumerate(_b): CODON[c1+c2+c3]=_aa[i*16+j*4+k]
tr=lambda s:''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
def charge(p): return sum(1 for c in p if c in "KR")-sum(1 for c in p if c in "DE")

def read_fasta_gz(path):
    recs=[]; name=None; buf=[]
    with gzip.open(path,"rt") as fh:
        for line in fh:
            line=line.rstrip("\n")
            if line.startswith(">"):
                if name is not None: recs.append((name,"".join(buf)))
                name=line[1:].split()[0]; buf=[]
            elif line: buf.append(line.strip())
    if name is not None: recs.append((name,"".join(buf)))
    return recs

def main():
    recs=read_fasta_gz(data("first_pass_intervals.fa.gz"))
    tot=Counter(); neg=[]; nspec=0; ncand=0; allwin=[]
    for sid,intron in recs:
        sp=sid.replace("_"," ")
        nspec+=1
        for m in re.finditer('(?=AG)',intron):
            i=m.start()+2
            if i+32>len(intron) or intron[i+30:i+32]!='GT': continue
            w=intron[i:i+30]
            if 'N' in w: continue
            p=tr(w)
            if '*' in p: continue
            c=charge(p); tot[c]+=1; ncand+=1; allwin.append((sp,p,c))
            if c<0: neg.append((sp,p,c))
    # Addition (not in the original script): which windows are the accepted ledger cassettes
    led={r["species"]:r["insert"] for r in csv.DictReader(open(LEDGER52,encoding="utf-8"),delimiter="\t") if r.get("species")}
    accepted=[(sp,p,c) for sp,p,c in allwin if led.get(sp)==p]
    neg_accepted=[x for x in neg if led.get(x[0])==x[1]]
    lines=[]
    lines.append("taxa scanned %d / all in-frame AG..GT 30-nt windows (accepted and rejected) %d"%(nspec,ncand))
    lines.append("net charge distribution:")
    for c in sorted(tot): lines.append("   %+d : %4d%s"%(c,tot[c]," negative" if c<0 else ""))
    lines.append("")
    lines.append("negative windows %d"%len(neg))
    for sp,p,c in neg[:12]: lines.append("   %-24s %s %+d"%(sp,p,c))
    txt="\n".join(lines)+"\n"
    print(txt,end="")
    with open(result("rejected_charge.txt"),"w",encoding="utf-8") as fh: fh.write(txt)
    out={"n_taxa_scanned":nspec,"n_windows":ncand,
         "charge_distribution":{("%+d"%c):tot[c] for c in sorted(tot)},
         "n_negative":len(neg),"n_minus3":tot.get(-3,0),
         "frac_negative":round(len(neg)/ncand,4) if ncand else None,
         "negatives":[[sp,p,c] for sp,p,c in neg],
         "n_windows_equal_to_ledger_cassette":len(accepted),
         "n_negative_equal_to_ledger_cassette":len(neg_accepted)}
    with open(result("rejected_charge.json"),"w",encoding="utf-8") as fh:
        fh.write(json.dumps(out,indent=1)+"\n")
    fail=0 if (nspec>0 and ncand>0) else 1
    print("GUARD_SUMMARY stage=rejected_charge taxa=%d windows=%d negative=%d minus3=%d fail=%d"
          %(nspec,ncand,len(neg),tot.get(-3,0),fail))
    sys.exit(fail)

if __name__=="__main__": main()
