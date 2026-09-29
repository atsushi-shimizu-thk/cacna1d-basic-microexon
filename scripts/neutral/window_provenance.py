#!/usr/bin/env python3
# @kind: tool
"""Establish which assembly each genome window came from (needs the whole genomes; not run by run.sh).

For each taxon in extract_introns.PROV: read the window FASTA header (strippedbyte=OFFSET, the offset in
the genome FASTA with newlines removed), stream the genome, and check that the 600,000 bases at OFFSET are
identical to the window. Prints the sequence record (seqid) that holds the window and the 0-based position
of the window on it; these are the window_start0 values recorded in extract_introns.PROV.

usage: window_provenance.py --windows DIR --genomes DIR
Exit status is non-zero if any window differs from its genome or from the recorded provenance.
"""
import os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_introns import PROV

def locate(genome, window):
    L = open(window).read().split('\n'); wseq = ''.join(L[1:]).upper()
    off = int(re.search(r'strippedbyte=(\d+)', L[0]).group(1)); n = len(wseq)
    p = subprocess.Popen(['gzip', '-dc', genome], stdout=subprocess.PIPE) if genome.endswith('.gz') else None
    fh = p.stdout if p else open(genome, 'rb')
    pos = 0; last = None; buf = bytearray(); inside = False
    for line in fh:
        line = line.rstrip(b'\n')
        if line.startswith(b'>'):
            if pos <= off: last = (pos, line.decode())
            elif pos < off + n: inside = True
        else:
            s = max(off, pos); e = min(off + n, pos + len(line))
            if s < e: buf += line[s - pos:e - pos].upper()
        pos += len(line)
        if pos >= off + n: break
    if p: p.kill()
    hpos, hl = last
    return hl[1:].split()[0], off - (hpos + len(hl)), (bytes(buf).decode() == wseq and not inside), hl

def main(argv):
    a = list(argv); wd = gd = None
    while a:
        k = a.pop(0)
        if k == '--windows': wd = a.pop(0)
        elif k == '--genomes': gd = a.pop(0)
        else: print(__doc__); return 2
    if not (wd and gd): print(__doc__); return 2
    n = fail = 0
    for key, sp, wdir, acc, aname, gfile, seqid, wfile, w0 in PROV:
        n += 1
        sid, start0, same, hl = locate(os.path.join(gd, gfile), os.path.join(wd, wdir, wfile))
        ok = same and sid == seqid.split()[0] and start0 == w0
        fail += 0 if ok else 1
        print("%s %-24s %s/%s -> %s window_start0=%d identical=%s | %s" % ("ok  " if ok else "FAIL", key, wdir, wfile, sid, start0, same, hl[:110]))
    print("GUARD_SUMMARY stage=window_provenance taxa=%d fail=%d" % (n, fail))
    return 1 if (fail or not n) else 0

if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
