#!/usr/bin/env python3
"""Independent verifier for covering / identifying / locating-dominating codes
(and their local variants) in the binary hypercube Q_n.

Usage:
    python3 verify.py KIND n FILE      KIND in {cover, id, ld, lid, lld}
    python3 verify.py selftest

Vertices are integers 0..2^n-1 (bit i = coordinate i). u ~ v iff popcount(u^v) == 1.
N[u] = {u} plus its n neighbours. I(u) = N[u] & C.

  cover : I(u) nonempty for all u
  id    : cover + I(u) != I(v) for all distinct u, v
  ld    : cover + I(u) != I(v) for all distinct non-codewords u, v
  lid   : cover + I(u) != I(v) for all adjacent u, v
  lld   : cover + I(u) != I(v) for all adjacent non-codewords u, v

Pure standard library. I(u) is computed as a frozenset of codewords.
"""
import sys

KINDS = ("cover", "id", "ld", "lid", "lld")


def closed_nbhd(u, n):
    return [u] + [u ^ (1 << i) for i in range(n)]


def check(kind, n, code):
    """Return (ok, message). code is a list of ints (may contain bad values)."""
    if kind not in KINDS:
        return False, "unknown kind %r" % kind
    if n < 0:
        return False, "n must be >= 0"
    N = 1 << n
    seen = set()
    for x in code:
        if not (0 <= x < N):
            return False, "vertex %d out of range [0, %d)" % (x, N)
        if x in seen:
            return False, "duplicate vertex %d" % x
        seen.add(x)
    C = frozenset(code)

    I = [frozenset(v for v in closed_nbhd(u, n) if v in C) for u in range(N)]

    for u in range(N):
        if not I[u]:
            return False, "vertex %d is not covered (I(%d) empty)" % (u, u)

    if kind == "cover":
        pass
    elif kind in ("id", "ld"):
        owner = {}
        for u in range(N):
            if kind == "ld" and u in C:
                continue
            key = I[u]
            if key in owner:
                return False, "I(%d) = I(%d) = %s" % (owner[key], u, sorted(key))
            owner[key] = u
    else:  # lid / lld: adjacent pairs only
        for u in range(N):
            for i in range(n):
                v = u ^ (1 << i)
                if v < u:
                    continue
                if kind == "lld" and (u in C or v in C):
                    continue
                if I[u] == I[v]:
                    return False, "adjacent %d,%d have I = %s" % (u, v, sorted(I[u]))
    return True, "VALID %s n=%d size=%d" % (kind, n, len(C))


def selftest():
    # Q_2 is the 4-cycle 0-1-3-2-0.
    cases = [
        # {0,1,2}: I(0)={0,1,2}, I(1)={0,1}, I(2)={0,2}, I(3)={1,2} -> all distinct.
        ("id", 2, [0, 1, 2], True),
        # {0,3}: I(0)={0}, I(1)={0,3}, I(2)={0,3}, I(3)={3}; I(1)=I(2) -> not id.
        ("id", 2, [0, 3], False),
        # 1,2 are both non-codewords with equal I -> not ld either.
        ("ld", 2, [0, 3], False),
        # But 1 and 2 are NOT adjacent (distance 2); all adjacent pairs differ -> lid, lld.
        ("lid", 2, [0, 3], True),
        ("lld", 2, [0, 3], True),
        ("cover", 2, [0, 3], True),
        # {0}: vertex 3 not covered.
        ("cover", 2, [0], False),
        # Full vertex set: I(u)=N[u]. In Q_1, N[0]=N[1]={0,1} -> not id (Q_1 has no id code).
        ("id", 1, [0, 1], False),
        # For n>=2 closed neighbourhoods in Q_n are pairwise distinct -> full set is id.
        ("id", 2, [0, 1, 2, 3], True),
        ("id", 3, list(range(8)), True),
        # Full set is always ld (no non-codewords). In Q_1, {0} is ld (one non-codeword).
        ("ld", 1, [0, 1], True),
        ("ld", 1, [0], True),
        # Q_1 has no lid code: the adjacent pair 0,1 always gets equal I.
        ("lid", 1, [0], False),
        ("lid", 1, [0, 1], False),
        # Q_3: {0,7} is a perfect code. Non-codewords 1,2,4 have I={0}, 3,5,6 have I={7}.
        # Equal-I non-codewords are at distance 2 (not adjacent) -> lld but not ld.
        # Codeword 0 and neighbour 1 both have I={0} -> not lid.
        ("cover", 3, [0, 7], True),
        ("lld", 3, [0, 7], True),
        ("ld", 3, [0, 7], False),
        ("lid", 3, [0, 7], False),
        # Input validation.
        ("id", 2, [0, 1, 1], False),
        ("id", 2, [0, 1, 4], False),
        ("id", 2, [0, -1, 2], False),
    ]
    bad = 0
    for kind, n, code, expect in cases:
        ok, msg = check(kind, n, code)
        status = "ok  " if ok == expect else "FAIL"
        if ok != expect:
            bad += 1
        print("%s %-5s Q_%d %-14s expect=%-5s got=%-5s %s"
              % (status, kind, n, code, expect, ok, msg))
    print("selftest: %d/%d passed" % (len(cases) - bad, len(cases)))
    return 0 if bad == 0 else 1


def main(argv):
    if len(argv) == 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) != 4:
        print("usage: verify.py KIND n FILE | verify.py selftest", file=sys.stderr)
        return 2
    kind = argv[1]
    try:
        n = int(argv[2])
    except ValueError:
        print("INVALID bad n %r" % argv[2])
        return 1
    try:
        with open(argv[3]) as f:
            toks = f.read().split()
    except OSError as e:
        print("INVALID cannot read file: %s" % e)
        return 1
    try:
        code = [int(t) for t in toks]
    except ValueError as e:
        print("INVALID non-integer token: %s" % e)
        return 1
    ok, msg = check(kind, n, code)
    print(msg if ok else "INVALID " + msg)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
