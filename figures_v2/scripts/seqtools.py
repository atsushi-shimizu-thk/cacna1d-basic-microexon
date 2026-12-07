#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Small sequence helpers shared by several areas (standard genetic code only).
(copy of repo_stage scripts/common/seqtools.py)"""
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
