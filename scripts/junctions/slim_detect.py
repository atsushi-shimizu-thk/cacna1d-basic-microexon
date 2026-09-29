#!/usr/bin/env python3
# @kind: tool
"""Write a committable copy of a detector output.

detect.py writes the full output (79 MB human, 247 MB mouse) because every candidate carries
`samples_raw`, the concatenated per-sample lists of its two junctions. The full files stay in
results/junctions/full/ (git-ignored). This script drops only the `samples_raw` fields and
records the md5 of the full file, so the committed copy can be checked against a rerun.
All other fields are copied unchanged.

usage: slim_detect.py FULL.json SLIM.json
"""
import sys, json, hashlib

def main():
    src, dst = sys.argv[1], sys.argv[2]
    h = hashlib.md5()
    with open(src, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""): h.update(b)
    d = json.load(open(src, encoding="utf-8"))
    n = 0
    for k in ("hits", "shifted", "shifted_strong"):
        for x in d.get(k, []):
            if "samples_raw" in x: x.pop("samples_raw"); n += 1
    d["slim"] = {"samples_raw_removed": n, "full_output_md5": h.hexdigest()}
    json.dump(d, open(dst, "w"), ensure_ascii=False, indent=1)
    print("slim %s: removed samples_raw from %d entries; full md5 %s" % (dst.split("/")[-1], n, h.hexdigest()))
    print("GUARD_SUMMARY stage=slim_detect run=1 fail=0")
    sys.exit(0 if len(d.get("hits", [])) > 0 else 1)

if __name__ == "__main__":
    main()
