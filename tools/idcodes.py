#!/usr/bin/env python3
"""Exact minimum identifying / locating-dominating / local-identifying codes in the hypercube Q_n
by integer programming (HiGHS).
usage: idcodes.py KIND n [time_limit] [--fix0]
  KIND: id (1-identifying), ld (locating-dominating), lid (local-identifying), lld (local locating-dominating)
Constraints (x_v = 1 iff v in C; N(v) open, N[v] closed neighbourhood):
  id : sum_{N[v]} x >= 1 for all v;  sum_{N[u] xor N[v]} x >= 1 for all u != v
  ld : x_v + sum_{N(v)} x >= 1;      x_u + x_v + sum_{N(u) xor N(v)} x >= 1 for all u != v
  lid: sum_{N[v]} x >= 1;            sum_{N[u] xor N[v]} x >= 1 for adjacent u, v
--fix0 sets x_0 = 1 (valid: Q_n is vertex-transitive and codes are nonempty).
"""
import sys, itertools
import numpy as np
import highspy

kind, n = sys.argv[1], int(sys.argv[2])
tl = float(sys.argv[3]) if len(sys.argv) > 3 and not sys.argv[3].startswith("--") else 600
N = 1 << n
Nb = [set([v ^ (1 << i) for i in range(n)]) for v in range(N)]
rows = []
for v in range(N):
    rows.append(sorted(Nb[v] | ({v})) if kind != "ld" else sorted(Nb[v] | {v}))
pairs = itertools.combinations(range(N), 2) if kind in ("id", "ld") else ((u, v) for u in range(N) for v in Nb[u] if u < v)
for u, v in pairs:
    if kind in ("ld", "lld"):
        s = (Nb[u] ^ Nb[v]) | {u, v}
    else:
        s = (Nb[u] | {u}) ^ (Nb[v] | {v})
    rows.append(sorted(s))
h = highspy.Highs(); h.setOptionValue("output_flag", True); h.setOptionValue("time_limit", tl)
h.setOptionValue("log_to_console", True)
for _ in range(N): h.addVar(0, 1)
h.changeColsCost(N, np.arange(N, dtype=np.int32), np.ones(N))
h.changeColsIntegrality(N, np.arange(N, dtype=np.int32), np.array([highspy.HighsVarType.kInteger] * N))
for r in rows:
    h.addRow(1, highspy.kHighsInf, len(r), np.array(r, dtype=np.int32), np.ones(len(r)))
if "--fix0" in sys.argv: h.changeColBounds(0, 1, 1)
h.run()
info = h.getInfo()
print("STATUS", h.modelStatusToString(h.getModelStatus()), "obj", info.objective_function_value, "bound", info.mip_dual_bound)
sol = np.array(h.getSolution().col_value)
print("CODE", [v for v in range(N) if sol[v] > 0.5])
