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
# lex-leader symmetry breaking for coordinate transpositions inside each block {0..k-1}, {k..n-1}
# (they fix vertex 0 and the prescribed set of codeword neighbours, so the constraints are sound).
top = card.nv
if "--nosb" not in sys.argv:
    blocks = [list(range(k)), list(range(k, n))]
    if "--m" in sys.argv:
        # second-level split (k >= 1): among e0+ej, j in 1..k-1 exactly the first m1 are codewords,
        # among j in k..n-1 exactly the first m2 (WLOG by S_{k-1} x S_{n-k} fixing coordinate 0).
        assert k >= 1
        m1, m2 = map(int, sys.argv[sys.argv.index("--m") + 1].split(","))
        A, B = list(range(1, k)), list(range(k, n))
        on = set(A[:m1]) | set(B[:m2])
        for j in range(1, n):
            v = 1 | (1 << j)
            allc.append([v + 1] if j in on else [-(v + 1)])
        blocks = [[0], A[:m1], A[m1:], B[:m2], B[m2:]]
    for blk in blocks:
        for a, b in itertools.combinations(blk, 2):
            def sw(v):
                ba, bb = (v >> a) & 1, (v >> b) & 1
                if ba != bb: v ^= (1 << a) | (1 << b)
                return v
            moved = [v for v in range(N) if sw(v) != v]
            # x <=lex x o sw over the moved variables in increasing vertex order
            top += 1; e = top; allc.append([e])
            for v in moved:
                x, y = v + 1, sw(v) + 1
                allc.append([-e, -x, y])
                top += 1; e2 = top
                allc.append([-e, x, y, e2]); allc.append([-e, -x, -y, e2])
                e = e2

if "--maxdeg" in sys.argv:
    # WLOG vertex 0 is a codeword with the maximum number k of codeword neighbours:
    # every codeword v has at most k codeword neighbours (conditional cardinality).
    for v in range(N):
        nb = [u + 1 for u in sorted(op(v))]
        enc = CardEnc.atmost(lits=nb, bound=k, top_id=top, encoding=EncType.seqcounter)
        top = max(top, enc.nv)
        for c in enc.clauses: allc.append(c + [-(v + 1)])
if "--cube" in sys.argv:
    # extra branching: comma-separated vertices and a bit pattern; each pattern fixes those vertices
    # (all 2^d patterns together cover the space, so the split is complete).
    vs, pat = sys.argv[sys.argv.index("--cube") + 1].split(":")
    vs = [int(x) for x in vs.split(",")]
    for i, v in enumerate(vs):
        allc.append([v + 1] if (int(pat) >> i) & 1 else [-(v + 1)])
proof = sys.argv[sys.argv.index("--proof") + 1] if "--proof" in sys.argv else None
t = time.time()
with Solver(name="cadical195", bootstrap_with=allc, with_proof=bool(proof)) as s:
    r = s.solve()
    print("SAT" if r else "UNSAT", f"n={n} M={M} k={k} t={time.time()-t:.1f}", flush=True)
    if r: print("CODE", [v for v in range(N) if s.get_model()[v] > 0])
    elif proof:
        open(proof, "w").write("\n".join(s.get_proof()) + "\n")
