#!/usr/bin/env python3
"""Independent checker for codes in the hypercube Q_n (vertices = integers 0..2^n-1, edges = Hamming distance 1).
usage: check_idcode.py KIND n "v1 v2 v3 ..."   (or a file with one vertex per line via @file)
KIND:
  id  : identifying code      — N[v]∩C nonempty and pairwise distinct over all vertices v
  ld  : locating-dominating   — every v not in C has N(v)∩C nonempty, pairwise distinct over v not in C
  lid : local identifying     — N[v]∩C nonempty for all v, distinct for every adjacent pair
  lld : local locating-dom.   — v not in C: N(v)∩C nonempty; distinct for adjacent pairs of non-codewords
Brute force over all vertices/pairs; prints OK/FAIL with the size.
"""
import sys
kind, n = sys.argv[1], int(sys.argv[2])
arg = sys.argv[3]
verts = [int(x) for x in (open(arg[1:]).read() if arg.startswith("@") else arg).replace(",", " ").split()]
C = set(verts); assert len(C) == len(verts), "duplicate vertices"
N = 1 << n
assert all(0 <= v < N for v in C)
def openN(v): return {v ^ (1 << i) for i in range(n)}
def trace(v, closed): return frozenset((openN(v) | ({v} if closed else set())) & C)
bad = None
if kind == "id":
    T = [trace(v, True) for v in range(N)]
    if any(not t for t in T): bad = "not dominating"
    elif len(set(T)) != N: bad = "two vertices share a trace"
elif kind == "ld":
    T = {v: trace(v, False) for v in range(N) if v not in C}
    if any(not t for t in T.values()): bad = "non-codeword not dominated"
    elif len(set(T.values())) != len(T): bad = "two non-codewords share a trace"
elif kind in ("lid", "lld"):
    closed = kind == "lid"
    for v in range(N):
        if kind == "lld" and v in C: continue
        if not trace(v, closed): bad = f"vertex {v} not dominated"; break
    if not bad:
        for u in range(N):
            for v in openN(u):
                if u < v and (kind == "lid" or (u not in C and v not in C)) and trace(u, closed) == trace(v, closed):
                    bad = f"adjacent {u},{v} share a trace"; break
            if bad: break
print(("FAIL " + bad) if bad else "OK", f"kind={kind} n={n} size={len(C)}")
sys.exit(1 if bad else 0)
