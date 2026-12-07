# @kind: tool  shared helpers for cacna1d_jme2_rerun (paths, Newick, ledger, GUARD_SUMMARY, slow HTTP)
# Python 3 standard library only.
import os, sys, csv, json, time, random, hashlib, urllib.request, urllib.error

HERE = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
INPUTS = os.path.join(HERE, "inputs")
DRY = os.environ.get("DRY", "") == "1"
DRY_LIMIT = int(os.environ.get("DRY_LIMIT", "3") or 3)
OUT = os.path.join(HERE, "results", "dry" if DRY else "run")      # --dry and the real run never share outputs
CACHE = os.path.join(HERE, "cache")                                # raw downloads; shared (the real run reuses --dry downloads)
MODE = "dry" if DRY else "run"

# The 10 nodes of the decision table (fixed 2026-11-19, before the run).
REPORT_NODES = ["Teleostei", "Sarcopterygii", "Tetrapoda", "Amniota", "Mammalia", "Theria",
                "Marsupialia", "Placentalia", "Cetacea", "Delphinidae"]
SECOND_PAIR_NODES = ["Theria", "Mammalia", "Delphinidae"]        # a 2nd leaf pair is fetched for these
DRY_NODES = ["Mammalia", "Theria", "Delphinidae"]                 # the 3 nodes fetched by --dry
NET_STATES = [-1, 0, 1, 2, 3, 4]                                  # observed range (ordered coding B)
NET_CODE = {-1: "A", 0: "B", 1: "C", 2: "D", 3: "E", 4: "F"}      # letters, so that sorting never depends on locale


def out(*parts):
    p = os.path.join(OUT, *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def cache(*parts):
    p = os.path.join(CACHE, *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def guard_summary(stage, run=0, skip=0, fail=0, na=0, extra=""):
    total = run + skip + fail + na
    print("GUARD_SUMMARY stage=%s run=%d skip=%d fail=%d na=%d total=%d%s"
          % (stage, run, skip, fail, na, total, (" " + extra) if extra else ""))
    sys.stdout.flush()
    return 1 if (fail > 0 or total == 0) else 0


# ------------------------------------------------------------------ Newick
class Node:
    def __init__(self, name=""):
        self.name = name; self.children = []; self.parent = None; self.length = None; self.tag = ""

    @property
    def is_leaf(self):
        return not self.children

    def leaves(self):
        return [n for n in walk(self) if n.is_leaf]


def parse_newick(s):
    """Topology + names (+ optional :length). No quoted labels, no comments (our files have none)."""
    s = "".join(x.strip() for x in s.split("\n"))
    if s.endswith(";"):
        s = s[:-1]
    pos = [0]

    def parse_node():
        node = Node()
        if pos[0] < len(s) and s[pos[0]] == "(":
            pos[0] += 1
            while True:
                child = parse_node(); child.parent = node; node.children.append(child)
                if s[pos[0]] == ",":
                    pos[0] += 1; continue
                if s[pos[0]] == ")":
                    pos[0] += 1; break
                raise ValueError("newick: unexpected %r at %d" % (s[pos[0]], pos[0]))
        start = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in ",()":
            pos[0] += 1
        tok = s[start:pos[0]].strip()
        if ":" in tok:
            tok, ln = tok.split(":", 1); node.length = float(ln)
        node.name = tok
        return node

    root = parse_node()
    if pos[0] != len(s):
        raise ValueError("newick: trailing input at %d" % pos[0])
    return root


def walk(node):
    yield node
    for c in node.children:
        for x in walk(c):
            yield x


def to_newick(node, lengths=True, tags=False):
    lab = node.name + (("{%s}" % node.tag) if (tags and node.tag) else "")
    if node.children:
        lab = "(" + ",".join(to_newick(c, lengths, tags) for c in node.children) + ")" + lab
    if lengths and node.length is not None and node.parent is not None:
        lab += ":%.6f" % node.length
    return lab


def read_tree52():
    with open(os.path.join(INPUTS, "tree52.nwk"), encoding="ascii") as fh:
        return parse_newick(fh.read())


def read_fixed15():
    with open(os.path.join(INPUTS, "fixed15.nwk"), encoding="ascii") as fh:
        return parse_newick(fh.read())


# ------------------------------------------------------------------ ledger
def read_ledger():
    with open(os.path.join(INPUTS, "ledger52.tsv"), encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("species")]
    for r in rows:
        r["order_i"] = int(r["order"]); r["net_i"] = int(r["net"].replace("+", ""))
        r["leaf"] = r["species"].replace(" ", "_")
    return rows


def ledger_order():
    return {r["leaf"]: r["order_i"] for r in read_ledger()}


def node_pairs(node, order, second=False, max_pairs=4):
    """Leaf pairs spanning `node` (one leaf from each child), in the fixed order written in the README:
    leaves of each child sorted by ledger order; pairs sorted by (i + j, i). The first pair is the
    primary; the rest are substitutes used only when TimeTree has no data for the pair before.
    second=True gives the pre-specified 2nd pair (2nd leaf on each side where a 2nd leaf exists)."""
    if len(node.children) != 2:
        raise ValueError("node %s is not bifurcating" % node.name)
    L = sorted((x.name for x in node.children[0].leaves()), key=lambda k: order[k])
    R = sorted((x.name for x in node.children[1].leaves()), key=lambda k: order[k])
    if second:
        return [(L[1] if len(L) > 1 else L[0], R[1] if len(R) > 1 else R[0])]
    idx = sorted(((i, j) for i in range(len(L)) for j in range(len(R))), key=lambda t: (t[0] + t[1], t[0]))
    return [(L[i], R[j]) for i, j in idx[:max_pairs]]


# ------------------------------------------------------------------ slow, polite HTTP
class Blocked(Exception):
    """HTTP 403 = the server refuses us. Never retry (rule B9)."""


class NoData(Exception):
    """The server answered, but has nothing for this request (e.g. 404)."""


USER_AGENT = "cacna1d_jme2_rerun/1.0 (academic research script; one request per 60-120 s; no personal address)"


def http_get(url, tries=3, timeout=60):
    """403 -> Blocked (no retry). 429/503 -> wait long (Retry-After or 300 s x 2^i). 400/404 -> NoData.
    Other errors -> retried after 60-120 s, then raised."""
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 403:
                raise Blocked("403 from %s (not retried)" % url)
            if e.code in (400, 404):
                raise NoData("HTTP %d" % e.code)
            if e.code in (429, 503):
                try:
                    wait = float(e.headers.get("Retry-After") or 0)
                except (TypeError, ValueError):
                    wait = 0
                wait = max(wait, 300.0 * (2 ** i))
                sys.stderr.write("  busy (HTTP %d), waiting %.0f s (%d/%d)\n" % (e.code, wait, i + 1, tries))
                time.sleep(wait); last = e; continue
            last = e
        except Exception as e:      # noqa: BLE001
            last = e
        sys.stderr.write("  request failed (%d/%d): %r\n" % (i + 1, tries, last))
        if i + 1 < tries:
            time.sleep(60 + random.random() * 60)
    raise IOError("gave up on %s: %r" % (url, last))


# ------------------------------------------------------------------ name tables (added 2026-11-19 after the first real run)
def read_aliases():
    """ledger species -> (name to ask NCBI for, expected taxid or '')"""
    d = {}
    p = os.path.join(INPUTS, "taxon_aliases.tsv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
            d[r["ledger_species"]] = (r["ncbi_query_name"], r.get("expected_taxid", "") or "")
    return d


def read_substitutes():
    """ledger leaf (with _) -> [substitute species, ...] in the written order; used by step 50 only when
    TimeTree has no data for every pair of a node."""
    d = {}
    p = os.path.join(INPUTS, "timetree_substitutes.tsv")
    if os.path.exists(p):
        rows = list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
        rows.sort(key=lambda r: int(r["order"]))
        for r in rows:
            d.setdefault(r["ledger_species"].replace(" ", "_"), []).append(r["substitute_species"])
    return d
