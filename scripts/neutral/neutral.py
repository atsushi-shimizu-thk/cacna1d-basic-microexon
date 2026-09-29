#!/usr/bin/env python3
# @kind: tool
"""Neutral expectation for the retained but unspliced Muroidea cassette (manuscript 2.7, 3.4, 5.11,
Supplementary Note 1).

Input : data/neutral/introns.json (env NEUTRAL_INTRONS): per taxon the intron that contains the cassette
        and the offset `i` of the 30-nt cassette in it.
Output: results/neutral/ (env NEUTRAL_RESULTS_DIR)
  intron_rates.json    per species pair: intron substitutions / aligned sites, rate, indel events
  subtree.json         Muroidea subtree length, expected vs observed substitutions and indels, Poisson P,
                       minimum attainable P (Muroidea and the Physeter x Kogia ceiling case)
  cassette.json        cassette alignments (pairwise 30-mers; each Muroidea element against Peromyscus)
  empirical_null.json  30-nt window null distributions under seven window rules (sensitivity)
  length_balance.json  net-length balance of indel events in 30-nt intron windows (coincidence test)

Method (the audit re-implementation; the script of the original analysis was not preserved):
* flanks: up to 490 nt of intron on each side of the cassette, excluding 10 nt next to the cassette and
  10 nt at the far end of the intron (splice signals +/-10 nt); upstream and downstream flanks are aligned
  separately with aln.gotoh (+2/-3/-5/-1) and their counts summed.
* rate = substitutions / aligned (gap-free) columns (uncorrected p-distance).
* Muroidea quartet ((Mus,Rattus),(Peromyscus,Cricetulus)): internal branch
  e = (d_MP + d_MC + d_RP + d_RC - 2 d_MR - 2 d_PC) / 4, subtree length T = d_MR + d_PC + e;
  expected substitutions in 30 nt = 30 T; one-sided Poisson P(K <= observed).
* expected indel events in 30 nt = 30 x (Mus x Rattus indel events / aligned columns) x T / d_MR.
* observed: each Muroidea element (acceptor to donor GT) aligned to Peromyscus, whose sequence equals the
  acceptor-intact hystricomorph outgroup (Heterocephalus glaber) and is taken as the ancestral state.
* minimum attainable P with 0 substitutions: exp(-30 x rate) (Poisson; binomial (1-rate)^30 also given).
"""
import itertools, json, math, os, statistics as st, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
from aln import gotoh, stats

INTRONS = os.environ.get("NEUTRAL_INTRONS", os.path.join(ROOT, "data", "neutral", "introns.json"))
OUT = os.environ.get("NEUTRAL_RESULTS_DIR", os.path.join(ROOT, "results", "neutral"))
D = json.load(open(INTRONS))
MUS, RAT, PER, CRI = "Mus_musculus", "Rattus_norvegicus", "Peromyscus_leucopus", "Cricetulus_griseus"
MURO = [MUS, RAT, PER, CRI]
SHORT = {MUS: "Mus", RAT: "Rattus", PER: "Peromyscus", CRI: "Cricetulus", "Bos_taurus": "Bos",
         "Hippopotamus_amphibius": "Hippopotamus", "Physeter_macrocephalus": "Physeter", "Kogia_breviceps": "Kogia"}
PAIRS = list(itertools.combinations(MURO, 2)) + [("Bos_taurus", "Hippopotamus_amphibius"),
                                                   ("Physeter_macrocephalus", "Kogia_breviceps")]
W, EX, N = 490, 10, 30

def flanks(sp, W=W, ex=EX):
    d = D[sp]; i = d['i']; s = d['intron']
    return s[max(ex, i - ex - W):i - ex], s[i + 30 + ex:min(len(s) - ex, i + 30 + ex + W)]
def cassette(sp): d = D[sp]; return d['intron'][d['i']:d['i'] + 30]
def element(sp):
    """Acceptor-to-donor element: from the cassette start to the nearest donor GT at +30 (else +31, +29)."""
    d = D[sp]; s = d['intron']; i = d['i']
    for off in (30, 31, 29):
        if s[i + off:i + off + 2] == "GT": return s[i:i + off]
    raise ValueError("no donor GT near %s" % sp)
def name(a, b): return "%s x %s" % (SHORT[a], SHORT[b])
def dump(fn, obj):
    with open(os.path.join(OUT, fn), "w") as fh: fh.write(json.dumps(obj, indent=1) + "\n")
def pois_le(k, lam): return sum(math.exp(-lam) * lam ** j / math.factorial(j) for j in range(k + 1))

os.makedirs(OUT, exist_ok=True)
nstage = 0

# ---- 1. intron rates ------------------------------------------------------------------------------
ALN = {}; rates = []
for a, b in PAIRS:
    tot = [0, 0, 0]; cols = []
    for k in (0, 1):
        _, c = gotoh(flanks(a)[k], flanks(b)[k]); cols.append(c)
        tot = [t + v for t, v in zip(tot, stats(c))]
    ALN[(a, b)] = cols
    rates.append({"pair": name(a, b), "a": a, "b": b, "substitutions": tot[0], "aligned": tot[1],
                  "rate": tot[0] / tot[1], "rate_4dp": "%.4f" % (tot[0] / tot[1]), "indel_events": tot[2],
                  "columns": [len(c) for c in cols]})
    print("intron  %-26s sub/aln = %d/%d  rate = %.4f  indel events = %d" % (name(a, b), tot[0], tot[1], tot[0] / tot[1], tot[2]))
dump("intron_rates.json", {"flank_nt": W, "excluded_nt": EX, "scores": "match +2, mismatch -3, gap open -5, gap extend -1",
                           "pairs": rates})
nstage += 1
R = {(r["a"], r["b"]): r for r in rates}
def d(a, b): return R[(a, b)]["rate"] if (a, b) in R else R[(b, a)]["rate"]

# ---- 2. cassette alignments ------------------------------------------------------------------------
pw = []
for a, b in itertools.combinations(MURO, 2):
    sc, c = gotoh(cassette(a), cassette(b)); s, al, ev = stats(c)
    pw.append({"pair": name(a, b), "substitutions": s, "aligned": al, "indel_events": ev, "score": sc})
for a, b in PAIRS[6:]:
    sc, c = gotoh(cassette(a), cassette(b)); s, al, ev = stats(c)
    pw.append({"pair": name(a, b), "substitutions": s, "aligned": al, "indel_events": ev, "score": sc})
anc = element(PER); per_sp = []; obs_sub = obs_ind = 0
for sp in (MUS, RAT, CRI):
    el = element(sp); sc, c = gotoh(el, anc); s, al, ev = stats(c)
    diffs = []; p = 0
    for x, y in c:                       # x = species, y = Peromyscus (ancestral); positions on Peromyscus
        if y != '-': p += 1
        if x != '-' and y != '-' and x != y: diffs.append("%s%d%s" % (y, p, x))
    per_sp.append({"species": sp, "element_nt": len(el), "substitutions": s, "indel_events": ev, "changes": diffs})
    obs_sub += s; obs_ind += ev
    print("cassette %-18s vs Peromyscus: element %d nt, substitutions %d %s, indel events %d" % (SHORT[sp], len(el), s, diffs, ev))
ra, pe = cassette(RAT), cassette(PER)
g_sc = gotoh(ra, pe)[0]; mm = sum(1 for x, y in zip(ra, pe) if x != y); u_sc = 2 * (30 - mm) - 3 * mm
print("cassette Rattus x Peromyscus: gapped score %d vs ungapped %d (%d/30 mismatches ungapped)" % (g_sc, u_sc, mm))
dump("cassette.json", {"pairwise_30mer": pw, "ancestral": "Peromyscus_leucopus", "elements_vs_ancestral": per_sp,
                       "observed_substitutions": obs_sub, "observed_indel_events": obs_ind,
                       "rattus_vs_peromyscus": {"gapped_score": g_sc, "ungapped_score": u_sc, "ungapped_mismatches": mm}})
nstage += 1

# ---- 3. subtree test ------------------------------------------------------------------------------
dMR, dPC = d(MUS, RAT), d(PER, CRI)
e = (d(MUS, PER) + d(MUS, CRI) + d(RAT, PER) + d(RAT, CRI) - 2 * dMR - 2 * dPC) / 4
T = dMR + dPC + e; lam = N * T; P = pois_le(obs_sub, lam)
mr = R[(MUS, RAT)]; ind_rate = mr["indel_events"] / mr["aligned"]; ind_exp = N * ind_rate * T / dMR
pk = R[("Physeter_macrocephalus", "Kogia_breviceps")]; bh = R[("Bos_taurus", "Hippopotamus_amphibius")]
ceil = {}
for key, r in (("Physeter x Kogia", pk), ("Bos x Hippopotamus", bh)):
    ceil[key] = {"rate": r["rate"], "percent_1dp": "%.1f%%" % (100 * r["rate"]), "percent_2dp": "%.2f%%" % (100 * r["rate"]),
                 "min_P_poisson": math.exp(-N * r["rate"]), "min_P_binomial": (1 - r["rate"]) ** N}
    ceil[key]["verdict"] = "indeterminate" if ceil[key]["min_P_poisson"] > 0.05 else "testable"
sub = {"quartet": "((Mus,Rattus),(Peromyscus,Cricetulus))", "internal_branch": e, "subtree_length": T,
       "subtree_length_4dp": "%.4f" % T, "expected_substitutions": lam, "expected_2dp": "%.2f" % lam,
       "observed_substitutions": obs_sub, "poisson_P_le_observed": P, "P_4dp": "%.4f" % P,
       "suppression_fold": lam / obs_sub if obs_sub else None, "min_P_muroidea": math.exp(-lam),
       "indel_rate_mus_rattus": ind_rate, "expected_indel_events": ind_exp, "expected_indel_2dp": "%.2f" % ind_exp,
       "observed_indel_events": obs_ind, "ceiling": ceil}
dump("subtree.json", sub)
print("subtree internal branch %.4f, total %.4f subs/site -> expected %.2f, observed %d, Poisson P(K<=%d) = %.4f (min attainable %.5f)"
      % (e, T, lam, obs_sub, obs_sub, P, math.exp(-lam)))
print("indels  expected %.2f in 30 nt (Mus x Rattus %d/%d = %.4f/site), observed %d" % (ind_exp, mr["indel_events"], mr["aligned"], ind_rate, obs_ind))
for k, v in ceil.items():
    print("ceiling %-20s intron divergence %s (%d/%d), min attainable P = %.2f (binomial %.2f) -> %s"
          % (k, v["percent_2dp"], R[[p for p in R if name(*p) == k][0]]["substitutions"], R[[p for p in R if name(*p) == k][0]]["aligned"],
             v["min_P_poisson"], v["min_P_binomial"], v["verdict"]))
nstage += 1

# ---- 4. empirical null (window-rule sensitivity) -------------------------------------------------
def null(a, b, cs, cols):
    V = {}
    for k, c in enumerate(cols):
        for s in range(0, len(c) - 29):
            w = c[s:s + 30]; g = any('-' in p for p in w); sb = sum(1 for x, y in w if x != y and x != '-' and y != '-')
            V.setdefault('any_step1', []).append(sb)
            if not g: V.setdefault('gapfree_step1', []).append(sb)
            if s % 3 == 0 and not g: V.setdefault('gapfree_step3', []).append(sb)
            if not g: V.setdefault('gapfree_k%d' % k, []).append(sb)
        pos = [i for i, (x, y) in enumerate(c) if x != '-']      # 30 nt of species a
        for s in range(0, len(pos) - 29):
            w = c[pos[s]:pos[s + 29] + 1]; sb = sum(1 for x, y in w if x != y and x != '-' and y != '-'); g = any('-' in p for p in w)
            V.setdefault('seqA_any', []).append(sb)
            if not g: V.setdefault('seqA_indel0', []).append(sb)
    res = {}
    for k in ("any_step1", "gapfree_step1", "gapfree_step3", "gapfree_k0", "gapfree_k1", "seqA_any", "seqA_indel0"):
        v = V.get(k, [])
        if not v: continue
        le = sum(1 for x in v if x <= cs)
        res[k] = {"n": len(v), "median": st.median(v), "le_cassette": le, "p": le / len(v), "p_4dp": "%.4f" % (le / len(v))}
    return res
RULES = {"any_step1": "all 30-column windows, step 1, gaps allowed (substitutions counted like the cassette)",
         "gapfree_step1": "gap-free 30-column windows, step 1, both flanks",
         "gapfree_step3": "gap-free 30-column windows, step 3, both flanks",
         "gapfree_k0": "gap-free windows, upstream flank only", "gapfree_k1": "gap-free windows, downstream flank only",
         "seqA_any": "windows of 30 nt of the first species, gaps allowed",
         "seqA_indel0": "windows of 30 nt of the first species, gap-free"}
TWO = ["any_step1", "gapfree_step1", "gapfree_step3", "seqA_any", "seqA_indel0"]
EN = {}
for a, b in ((RAT, PER), (MUS, RAT), ("Bos_taurus", "Hippopotamus_amphibius")):
    cs = stats(gotoh(cassette(a), cassette(b))[1])[0]
    r = null(a, b, cs, ALN[(a, b)] if (a, b) in ALN else None)
    ps = [r[k]["p"] for k in TWO]; ss = [r[k]["p"] for k in ("gapfree_k0", "gapfree_k1")]
    EN[name(a, b)] = {"cassette_substitutions": cs, "rules": r, "two_flank_p_min": min(ps), "two_flank_p_max": max(ps),
                      "single_flank_p_max": max(ss)}
    for k, v in r.items():
        print("null    %-24s %-14s n=%-5d median=%-4g p=%.4f  (cassette %d)" % (name(a, b), k, v["n"], v["median"], v["p"], cs))
    print("null    %-24s two-flank p range %.4f-%.4f; single flank max %.4f" % (name(a, b), min(ps), max(ps), max(ss)))
dump("empirical_null.json", {"note": "the p value depends on how windows containing alignment gaps are treated; "
                             "reported as a sensitivity range, not as a single p", "rule_definitions": RULES,
                             "two_flank_rules": TWO, "pairs": EN})
nstage += 1

# ---- 5. length balance (coincidence test for the Rattus net-length 0) -----------------------------
EV = []; EVP = {}
for a, b in itertools.combinations(MURO, 2):
    for c in ALN[(a, b)]:
        ev = []; prev = None
        for i, (x, y) in enumerate(c):
            g = 'D' if y == '-' else ('I' if x == '-' else None)
            if g and g == prev: ev[-1][1] = i; ev[-1][3] += 1
            elif g: ev.append([i, i, g, 1])
            prev = g
        EV.append((len(c), ev)); EVP.setdefault(name(a, b), []).append([len(c), ev])
allev = [x for _, E in EV for x in E]
size = {}
for x in allev: size[x[3]] = size.get(x[3], 0) + 1
def balance(rule):
    n2 = z2 = m2 = n1 = z1 = m1 = 0
    for L, E in EV:
        for s in range(0, L - 29):
            e_ = s + 29
            if rule == "start": Wv = [x for x in E if s <= x[0] <= e_]
            elif rule == "end": Wv = [x for x in E if s <= x[1] <= e_]
            elif rule == "contained": Wv = [x for x in E if x[0] >= s and x[1] <= e_]
            else: Wv = [x for x in E if x[1] >= s and x[0] <= e_]
            net = sum(x[3] if x[2] == 'I' else -x[3] for x in Wv)
            if len(Wv) >= 2: n2 += 1; z2 += net == 0; m2 += net % 3 == 0
            if len(Wv) >= 1: n1 += 1; z1 += net == 0; m1 += net % 3 == 0
    return {"windows_ge2": n2, "net0_ge2": z2, "F_net0_given_ge2": z2 / n2, "mod3_ge2": m2, "F_mod3_given_ge2": m2 / n2,
            "windows_ge1": n1, "net0_ge1": z1, "F_net0_given_ge1": z1 / n1, "mod3_ge1": m1, "F_mod3_given_ge1": m1 / n1}
LB = {r: balance(r) for r in ("start", "end", "contained", "overlap")}
F1 = LB["start"]["F_net0_given_ge2"]
lb = {"events": len(allev), "insert_events": sum(1 for x in allev if x[2] == 'I'), "delete_events": sum(1 for x in allev if x[2] == 'D'),
      "size_distribution": {str(k): size[k] for k in sorted(size)}, "primary_rule": "start",
      "rule_definitions": {"start": "an event belongs to a 30-column window if its first column lies in it (step 1)",
                           "end": "... if its last column lies in it", "contained": "... if it lies wholly inside it",
                           "overlap": "... if any of its columns lies in it"},
      "rules": LB, "F1": F1, "F1_4dp": "%.4f" % F1,
      "post_hoc_2_lineages": 1 - (1 - F1) ** 2, "post_hoc_4_lineages": 1 - (1 - F1) ** 4,
      "lineages_with_indels": 2, "lineages_net_length_0": 1,
      "events_per_alignment": EVP, "events_format": "per pair: [upstream, downstream] = [alignment columns, "
      "[[first column, last column, D (gap in the second species) or I (gap in the first), length], ...]]"}
dump("length_balance.json", lb)
print("balance indel events %d (insertions %d / deletions %d); 1-nt %d, 2-nt %d, 3-nt %d"
      % (len(allev), lb["insert_events"], lb["delete_events"], size.get(1, 0), size.get(2, 0), size.get(3, 0)))
for r, v in LB.items():
    print("balance rule %-9s P(net 0 | >=2 events) = %d/%d = %.4f; P(net = 0 mod 3 | >=2) = %.4f"
          % (r, v["net0_ge2"], v["windows_ge2"], v["F_net0_given_ge2"], v["F_mod3_given_ge2"]))
print("balance post-hoc correction (primary rule): 2 lineages %.3f, 4 lineages %.3f" % (lb["post_hoc_2_lineages"], lb["post_hoc_4_lineages"]))
nstage += 1
print("GUARD_SUMMARY stage=neutral taxa=%d pairs=%d outputs=%d fail=0" % (len(D), len(PAIRS), nstage))
sys.exit(0 if nstage == 5 and len(D) == 8 else 1)
