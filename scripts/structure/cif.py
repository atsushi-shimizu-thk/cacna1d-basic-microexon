# @kind: tool
"""Minimal mmCIF reader for the deposited CaV1.3 structures (numpy only).
Reads model 1, ATOM records, first alternate location, auth numbering."""
import gzip, shlex
import numpy as np

def _lines(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return fh.read().split("\n")

def read(path):
    L = _lines(path); i = 0; atoms = []; meta = {}
    while i < len(L):
        if L[i].startswith("_em_3d_reconstruction.resolution "):
            meta["resolution"] = L[i].split()[1]
        if L[i].startswith("loop_") and i + 1 < len(L) and L[i + 1].startswith("_atom_site."):
            j = i + 1; cols = []
            while L[j].startswith("_atom_site."):
                cols.append(L[j].strip().split(".")[1]); j += 1
            ix = {c: k for k, c in enumerate(cols)}; seen = set()
            while j < len(L) and (L[j].startswith("ATOM") or L[j].startswith("HETATM")):
                t = L[j].split(); j += 1
                if t[ix["group_PDB"]] != "ATOM" or t[ix["pdbx_PDB_model_num"]] != "1" or t[ix["type_symbol"]] == "H":
                    continue
                key = (t[ix["auth_asym_id"]], int(t[ix["auth_seq_id"]]), t[ix["auth_atom_id"]])
                if key in seen:
                    continue
                seen.add(key)
                atoms.append(dict(chain=key[0], resi=key[1], atom=key[2], resn=t[ix["auth_comp_id"]],
                                  el=t[ix["type_symbol"]],
                                  xyz=(float(t[ix["Cartn_x"]]), float(t[ix["Cartn_y"]]), float(t[ix["Cartn_z"]]))))
            i = j; continue
        i += 1
    return atoms, meta

def ca(atoms, chain="A"):
    return {a["resi"]: np.array(a["xyz"]) for a in atoms if a["chain"] == chain and a["atom"] == "CA"}
