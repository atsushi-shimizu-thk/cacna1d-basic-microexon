#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Small sequence helpers shared by several areas (standard genetic code only).

tr(s)      translate a DNA string codon by codon from frame 0 (unknown codon -> 'X', stop -> '*')
rc(s)      reverse complement (A/C/G/T/N)
charge(p)  net charge of a peptide = (K+R) - (D+E)

These functions are copied verbatim (logic unchanged) from the helper library of the
cassette-locus terminal package (lib/_common.py: CODON, COMP, rc, tr, charge).
"""
CODON = {}
_b = 'TCAG'
_aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for _i, _c1 in enumerate(_b):
    for _j, _c2 in enumerate(_b):
        for _k, _c3 in enumerate(_b):
            CODON[_c1 + _c2 + _c3] = _aa[_i * 16 + _j * 4 + _k]
COMP = str.maketrans('ACGTN', 'TGCAN')

def rc(s):
    return s.translate(COMP)[::-1]

def tr(s):
    return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))

def charge(p):
    return sum(1 for c in p if c in "KR") - sum(1 for c in p if c in "DE")
