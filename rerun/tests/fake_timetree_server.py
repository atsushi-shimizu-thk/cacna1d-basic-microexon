#!/usr/bin/env python3
# @kind: tool  TEST FIXTURE ONLY. A local stand-in for api.timetree.org/pairwise/<a>/<b>/json.
# The JSON keys are those seen in a real answer on 2026-11-19 (pair 9606/9258, read through WebFetch).
# Ages are FAKE (node height x 7.3 Myr), with three deliberate cases:
#   Amniota = same age as Tetrapoda (tie -> the 0.1 Myr rule) ; first pair of Reptilia -> 404 (substitution) ;
#   2nd pair of Theria -> a different age (pair2_differs).
import sys, os, json, csv
from http.server import BaseHTTPRequestHandler, HTTPServer
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C
rows = C.read_ledger(); leaf_of = {str(900000 + r["order_i"]): r["leaf"] for r in rows if r["leaf"] != "Leucoraja_erinacea"}
leaf_of["7782"] = "Leucoraja_erinacea"; leaf_of["900101"] = "EDENI"; leaf_of["900102"] = "BOREALIS"
t = C.read_tree52(); par = {}
for n in C.walk(t):
    for c in n.children:
        par[c.name] = n
def height(n): return 0 if n.is_leaf else 1 + max(height(c) for c in n.children)
age = {n.name: height(n) * 7.3 for n in C.walk(t) if not n.is_leaf}
age["Amniota"] = age["Tetrapoda"]
def mrca(a, b):
    anc = []; x = a
    while x in par: x = par[x].name; anc.append(x)
    x = b
    while x in par:
        x = par[x].name
        if x in anc: return x
hits = [0]
class H(BaseHTTPRequestHandler):
    def log_message(self, *a): pass
    def do_GET(self):
        hits[0] += 1
        p = self.path.strip("/").split("/")
        try:
            a, b = leaf_of[p[1]], leaf_of[p[2]]
        except Exception:
            self.send_response(404); self.end_headers(); return
        if "Balaenoptera_ricei" in (a, b):          # as seen for real on 2026-11-19 (HTTP status not recorded)
            out = json.dumps({"type": "SearchTaxaException", "message": "No molecular data found for this query.", "version": 20260820}).encode()
            self.send_response(200); self.send_header("Content-Type", "application/json"); self.end_headers(); self.wfile.write(out); return
        if "EDENI" in (a, b):                       # also without data in the fixture -> the 2nd substitute is exercised
            self.send_response(404); self.end_headers(); return
        sub = {"BOREALIS": "Balaenoptera_ricei"}
        ra, rb = sub.get(a, a), sub.get(b, b)
        m = mrca(ra, rb)
        if m == "Reptilia" and a == "Anolis_carolinensis" and b == "Columba_livia":
            self.send_response(404); self.end_headers(); return
        v = age[m]
        if m == "Theria" and a != "Monodelphis_domestica":
            v += 3.21
        body = {"taxon_a": a, "taxon_b": b, "taxon_a_id": int(p[1]), "taxon_b_id": int(p[2]),
                "scientific_name_a": a.replace("_", " "), "scientific_name_b": b.replace("_", " "),
                "sum_simple_mol_time": v, "sum_median_time": v, "all_total": 3, "version": 20260820,
                "studies": {"time_estimates": "", "precomputed_age": v + 0.00001, "precomputed_ci_low": v * 0.9,
                            "precomputed_ci_high": v * 1.1, "adjusted_age": round(v, 5)}}
        out = json.dumps(body).encode()
        self.send_response(200); self.send_header("Content-Type", "application/json"); self.end_headers(); self.wfile.write(out)
HTTPServer(("127.0.0.1", int(sys.argv[1])), H).serve_forever()
