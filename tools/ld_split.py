#!/usr/bin/env python3
"""Is there a locating-dominating code of size <= M in Q_n containing vertex 0 with exactly the
first k neighbours of 0 (vertices 1,2,4,...,2^(k-1)) as codewords and the other neighbours not?
(Every LD code is, up to an automorphism of Q_n, of this form for some k: translate a codeword to 0,
then permute coordinates.) CaDiCaL via PySAT; optional DRAT proof.
usage: ld_split.py n M k [--proof FILE]"""
import sys, itertools, time
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
n, M, k = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
N = 1 << n
def op(v): return {v ^ (1 << i) for i in range(n)}
cls = [sorted(op(v) | {v}) for v in range(N)]
for u, v in itertools.combinations(range(N), 2):
    cls.append(sorted((op(u) ^ op(v)) | {u, v}))
cls = [[x + 1 for x in c] for c in cls]
cls.append([1])
for i in range(n):
    cls.append([(1 << i) + 1] if i < k else [-((1 << i) + 1)])
card = CardEnc.atmost(lits=list(range(1, N + 1)), bound=M, top_id=N, encoding=EncType.seqcounter)
allc = cls + card.clauses
proof = sys.argv[sys.argv.index("--proof") + 1] if "--proof" in sys.argv else None
t = time.time()
with Solver(name="cadical195", bootstrap_with=allc, with_proof=bool(proof)) as s:
    r = s.solve()
    print("SAT" if r else "UNSAT", f"n={n} M={M} k={k} t={time.time()-t:.1f}", flush=True)
    if r: print("CODE", [v for v in range(N) if s.get_model()[v] > 0])
    elif proof:
        open(proof, "w").write("\n".join(s.get_proof()) + "\n")
