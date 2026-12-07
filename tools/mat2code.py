#!/usr/bin/env python3
"""Expand a matrix-method certificate (output of src/mat.c) into the explicit list of codewords.
usage: mat2code.py certfile > codewords.txt
Certificate: first line "n m R s q"; then the columns of H (n of them for q=2; 2n for q=4, where
coordinate i uses columns 2i and 2i+1 and symbol v contributes (v&1)*col[2i] xor (v>>1)*col[2i+1]);
then the s syndromes. Codewords are all x in F_q^n with H x in S. Output: digit strings."""
import sys
import numpy as np

with open(sys.argv[1]) as f:
    head = f.readline().split()
    n, m, R, s, q = map(int, head)
    rest = [int(t) for t in f.read().split()]
ncol = 2 * n if q == 4 else n
cols, S = rest[:ncol], set(rest[ncol:ncol + s])
assert len(S) == s
def t3add_vec(A, b):
    A = A.copy(); r = np.zeros_like(A); p = 1
    for _ in range(m):
        r += ((A % 3 + b % 3) % 3) * p; A //= 3; b //= 3; p *= 3
    return r
# syndrome of every word, built coordinate by coordinate
syn = np.zeros(1, dtype=np.int64)
for i in range(n):
    if q == 3:
        def mul(v, a):
            r, p = 0, 1
            while v:
                r += ((v % 3) * a % 3) * p; v //= 3; p *= 3
            return r
        vals = np.array([0, cols[i], mul(cols[i], 2)], dtype=np.int64)
        # ternary syndromes add digit-wise mod 3, not by xor
        syn = np.concatenate([t3add_vec(syn, int(b)) for b in vals])
        continue
    if q == 2:
        vals = np.array([0, cols[i]], dtype=np.int64)
    else:
        a, b = cols[2 * i], cols[2 * i + 1]
        vals = np.array([0, a, b, a ^ b], dtype=np.int64)
    # word index = sum digit_i * q^i  -> new axis is the slowest so far; we build index-major order
    syn = (syn[None, :] ^ vals[:, None]).reshape(-1)   # digit i becomes the most significant
words = np.where(np.isin(syn, np.array(sorted(S), dtype=np.int64)))[0]
out = []
for x in words:
    d = []
    for i in range(n):
        d.append(str(x % q)); x //= q
    out.append("".join(d))
sys.stdout.write("\n".join(out) + "\n")
