#!/usr/bin/env python3
"""Expand a mixed matrix-method certificate (output of src/wmix.c) into explicit codewords.
usage: mix2code.py certfile > words.txt
Certificate: "t b a c R s"; t ternary columns (base-3 integers, digit k = row k), b binary columns
(integers, bit k = row k), s syndromes (group index u + 3^a v). A word (x, y) in Z3^t x Z2^b is a
codeword iff (sum_i x_i h_i mod 3, xor_j y_j g_j) is in S. Output: digit strings, ternary
coordinates first, then binary (radices 3,..,3,2,..,2)."""
import sys, itertools
import numpy as np
with open(sys.argv[1]) as f:
    t, b, a, c, R, s = map(int, f.readline().split())
    rest = [int(x) for x in f.read().split()]
tc, bc, S = rest[:t], rest[t:t + b], set(rest[t + b:t + b + s])
assert len(S) == s
N3 = 3 ** a
def tdig(v): return [(v // 3 ** k) % 3 for k in range(a)]
tcd = np.array([tdig(v) for v in tc], dtype=np.int64).reshape(t, a)
out = []
pw = np.array([3 ** k for k in range(a)], dtype=np.int64)
for x in itertools.product(range(3), repeat=t):
    u = (np.array(x, dtype=np.int64) @ tcd) % 3 if t else np.zeros(a, dtype=np.int64)
    uidx = int((u * pw).sum())
    for y in itertools.product(range(2), repeat=b):
        v = 0
        for j, bit in enumerate(y):
            if bit: v ^= bc[j]
        if uidx + N3 * v in S:
            out.append("".join(map(str, x)) + "".join(map(str, y)))
sys.stdout.write("\n".join(out) + "\n")
