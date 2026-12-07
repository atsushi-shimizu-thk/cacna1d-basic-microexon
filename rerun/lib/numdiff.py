# @kind: tool  reads HyPhy log text on stdin; prints the largest relative difference between "cached" and
# "directly computed" likelihoods that HyPhy reported (its numerical self-check), or "none reported".
# Bound of rule 10: relative difference <= 1e-6; above it the line starts with TOO_LARGE.
import sys, re
BOUND = 1e-6
best = None
for m in re.finditer(r"cached likelihood =\s*([-0-9.eE+]+), directly computed likelihood =\s*([-0-9.eE+]+)", sys.stdin.read()):
    try:
        a = float(m.group(1).rstrip(".")); b = float(m.group(2).rstrip("."))
    except ValueError:
        continue
    if b == 0:
        continue
    rel = abs((a - b) / b)
    if best is None or rel > best[0]:
        best = (rel, a, b)
if best is None:
    print("none reported")
else:
    print("%srelative difference %.2e (cached %.6f, direct %.6f; bound %.0e)" % ("TOO_LARGE " if best[0] > BOUND else "", best[0], best[1], best[2], BOUND))
