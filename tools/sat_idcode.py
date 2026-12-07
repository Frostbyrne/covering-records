#!/usr/bin/env python3
"""SAT cross-check (CaDiCaL via PySAT): is there a code of size <= M of the given kind in Q_n?
usage: sat_idcode.py KIND n M [--fix0] [--proof FILE]
Same constraints as idcodes.py, independently encoded as clauses; cardinality by a totalizer/seqcounter.
With --proof, writes the DRAT proof and the CNF (FILE.cnf) when UNSAT."""
import sys, itertools, time
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
kind, n, M = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
N = 1 << n
def op(v): return {v ^ (1 << i) for i in range(n)}
cls = []
for v in range(N):
    cls.append(sorted((op(v) | {v})))           # domination (closed nbhd; for LD kinds x_v counts too)
if kind in ("id", "ld"): pairs = itertools.combinations(range(N), 2)
else: pairs = ((u, v) for u in range(N) for v in op(u) if u < v)
for u, v in pairs:
    if kind in ("ld", "lld"): s = (op(u) ^ op(v)) | {u, v}
    else: s = (op(u) | {u}) ^ (op(v) | {v})
    cls.append(sorted(s))
cls = [[x + 1 for x in c] for c in cls]
if "--fix0" in sys.argv: cls.append([1])
card = CardEnc.atmost(lits=list(range(1, N + 1)), bound=M, top_id=N, encoding=EncType.seqcounter)
allc = cls + card.clauses
proof = sys.argv[sys.argv.index("--proof") + 1] if "--proof" in sys.argv else None
t = time.time()
with Solver(name="cadical195", bootstrap_with=allc, with_proof=bool(proof)) as s:
    r = s.solve()
    print("SAT" if r else "UNSAT", f"kind={kind} n={n} M={M} clauses={len(allc)} vars={card.nv} t={time.time()-t:.1f}")
    if r: print("CODE", [v for v in range(N) if s.get_model()[v] > 0])
    elif proof:
        open(proof, "w").write("\n".join(s.get_proof()) + "\n")
        with open(proof + ".cnf", "w") as f:
            f.write(f"p cnf {card.nv} {len(allc)}\n")
            for c in allc: f.write(" ".join(map(str, c)) + " 0\n")
