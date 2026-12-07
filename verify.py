#!/usr/bin/env python3
"""Independent exact verifier for covering codes in mixed-radix Hamming spaces.

usage: verify.py RADICES R codefile
  RADICES  comma-separated alphabet sizes per coordinate, e.g. 3,3,3,2,2
  codefile one codeword per line, a string of digits (coordinate 0 first)

Checks: every line has the right length and digits in range, there are no
duplicate codewords, and every word of the space is within Hamming distance R
of some codeword. The coverage check is exact. It runs R rounds of dilation
over a boolean array of the whole space: after round r, covered[x] is true iff
d(x, C) <= r. It does not share code with the search program.
Prints "OK size=M n=.. R=.." and exits 0 on success.
"""
import sys
import numpy as np


def main():
    rad = [int(t) for t in sys.argv[1].split(",")]
    R = int(sys.argv[2])
    words = [l.strip() for l in open(sys.argv[3]) if l.strip()]
    n = len(rad)
    shape = tuple(reversed(rad))  # numpy axis k corresponds to coordinate n-1-k
    seen = set()
    cov = np.zeros(shape, dtype=bool)
    for w in words:
        assert len(w) == n, f"bad length: {w}"
        d = [int(c) for c in w]
        assert all(0 <= d[i] < rad[i] for i in range(n)), f"digit out of range: {w}"
        assert w not in seen, f"duplicate codeword {w}"
        seen.add(w)
        cov[tuple(reversed(d))] = True
    for _ in range(R):
        new = cov.copy()
        for ax in range(n):
            q = shape[ax]
            # any word differing from a covered word in coordinate ax only
            anyc = cov.any(axis=ax, keepdims=True)
            new |= np.broadcast_to(anyc, shape)
        cov = new
    nunc = int(cov.size - cov.sum())
    if nunc:
        print(f"FAIL uncovered={nunc} size={len(words)}")
        sys.exit(1)
    print(f"OK size={len(words)} n={n} R={R} space={cov.size}")


if __name__ == "__main__":
    main()
