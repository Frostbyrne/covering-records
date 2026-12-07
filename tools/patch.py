#!/usr/bin/env python3
"""Exact minimum patch: given a base code (fixed) that leaves some words uncovered, find the
minimum number of extra words covering all uncovered words (set cover solved exactly by HiGHS).
Optionally also allow dropping base words that become redundant.
usage: patch.py RADICES R basefile outfile
Writes base + patch to outfile and prints sizes."""
import sys, itertools
import numpy as np
import highspy

rad = [int(t) for t in sys.argv[1].split(",")]; R = int(sys.argv[2])
base = [l.strip() for l in open(sys.argv[3]) if l.strip()]
n = len(rad); N = int(np.prod(rad))
w = [1] * n
for i in range(1, n): w[i] = w[i - 1] * rad[i - 1]
def idx(s): return sum(int(c) * w[i] for i, c in enumerate(s))
def dig(x): return [(x // w[i]) % rad[i] for i in range(n)]
pats = []
for k in range(R + 1):
    for pos in itertools.combinations(range(n), k):
        for inc in itertools.product(*[range(1, rad[p]) for p in pos]):
            pats.append((pos, inc))
def ball(x):
    d = dig(x); out = []
    for pos, inc in pats:
        y = x
        for p, e in zip(pos, inc): y += (((d[p] + e) % rad[p]) - d[p]) * w[p]
        out.append(y)
    return out
cov = np.zeros(N, bool)
for s in base: cov[ball(idx(s))] = True
unc = np.where(~cov)[0]
print(f"base {len(base)} uncovered {len(unc)}")
if len(unc) == 0: sys.exit(0)
cand = sorted({y for u in unc for y in ball(int(u))})
uidx = {int(u): i for i, u in enumerate(unc)}
h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("time_limit", 600.0)
nc = len(cand)
for _ in range(nc): h.addVar(0, 1)
h.changeColsCost(nc, np.arange(nc, dtype=np.int32), np.ones(nc))
h.changeColsIntegrality(nc, np.arange(nc, dtype=np.int32), np.array([highspy.HighsVarType.kInteger] * nc))
rows = [[] for _ in unc]
for j, c in enumerate(cand):
    for y in ball(c):
        if y in uidx: rows[uidx[y]].append(j)
for r in rows:
    h.addRow(1, highspy.kHighsInf, len(r), np.array(r, dtype=np.int32), np.ones(len(r)))
h.run()
sol = np.array(h.getSolution().col_value)
patch = [cand[j] for j in range(nc) if sol[j] > 0.5]
print(f"min patch {len(patch)} status {h.modelStatusToString(h.getModelStatus())} -> total {len(base) + len(patch)}")
with open(sys.argv[4], "w") as f:
    for s in base: f.write(s + "\n")
    for x in patch: f.write("".join(map(str, dig(x))) + "\n")
