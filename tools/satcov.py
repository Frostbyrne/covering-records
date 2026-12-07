#!/usr/bin/env python3
"""Decide whether a covering code of size <= M exists, by SAT (CaDiCaL via PySAT).
usage: satcov.py RADICES R M [timeout_s] [--proof FILE]
Encoding: one variable per word (is a codeword); for every word y, a clause "some codeword lies
in the radius-R ball of y"; a cardinality constraint (sequential counter) "at most M codewords".
Symmetry breaking: word 0 is a codeword (sound: translations act transitively on the space).
Prints SAT + the code (and checks it), or UNSAT."""
import sys, itertools, time
from pysat.formula import CNF
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

rad = [int(t) for t in sys.argv[1].split(",")]; R = int(sys.argv[2]); M = int(sys.argv[3])
n = len(rad); N = 1
w = []
for q in rad: w.append(N); N *= q
def digits(x): return [(x // w[i]) % rad[i] for i in range(n)]
pats = []
for k in range(R + 1):
    for pos in itertools.combinations(range(n), k):
        for inc in itertools.product(*[range(1, rad[p]) for p in pos]):
            pats.append((pos, inc))
def ball(x):
    d = digits(x); out = []
    for pos, inc in pats:
        y = x
        for p, e in zip(pos, inc): y += (((d[p] + e) % rad[p]) - d[p]) * w[p]
        out.append(y)
    return out
cnf = CNF()
for y in range(N): cnf.append([v + 1 for v in ball(y)])
cnf.append([1])  # word 0 in the code
card = CardEnc.atmost(lits=list(range(1, N + 1)), bound=M, top_id=N, encoding=EncType.seqcounter)
cnf.extend(card.clauses)
proof = None
if "--proof" in sys.argv: proof = sys.argv[sys.argv.index("--proof") + 1]
t = time.time()
with Solver(name="cadical195", bootstrap_with=cnf.clauses, with_proof=bool(proof)) as s:
    res = s.solve()
    print(("SAT" if res else "UNSAT"), f"N={N} M={M} vars={card.nv} clauses={len(cnf.clauses)} t={time.time()-t:.1f}", flush=True)
    if res:
        model = s.get_model(); code = [v for v in range(N) if model[v] > 0]
        cov = set()
        for c in code: cov.update(ball(c))
        assert len(cov) == N
        print("code:", " ".join("".join(map(str, digits(c))) for c in code))
    elif proof:
        with open(proof, "w") as f: f.write("\n".join(s.get_proof()) + "\n")
        cnf.to_file(proof + ".cnf")
