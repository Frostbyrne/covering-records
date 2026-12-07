#!/usr/bin/env python3
"""Independent verifier for covering / identifying / locating-dominating codes
(and their local variants) in the binary hypercube Q_n.

Usage:
    python3 verify.py KIND n FILE [r]  KIND in {cover, id, ld, lid, lld}; r defaults to 1
    python3 verify.py selftest

Vertices are integers 0..2^n-1 (bit i = coordinate i). d(u,v) = popcount(u^v).
B_r(u) = {v : d(u,v) <= r}. I(u) = I_r(u) = B_r(u) & C.  (r=1: B_1(u) = N[u].)

  cover : I(u) nonempty for all u
  id    : cover + I(u) != I(v) for all distinct u, v
  ld    : cover + I(u) != I(v) for all distinct non-codewords u, v
  lid   : cover + I(u) != I(v) for all adjacent u, v       (r = 1 only)
  lld   : cover + I(u) != I(v) for all adjacent non-codewords u, v  (r = 1 only)

Pure standard library. I(u) is computed as a frozenset of codewords by brute
force over the ball offsets (all masks of weight <= r); fine for n <= 14.
"""
import sys

KINDS = ("cover", "id", "ld", "lid", "lld")


def ball_offsets(n, r):
    """All x in [0, 2^n) with popcount(x) <= r, so B_r(u) = {u ^ x}."""
    return [x for x in range(1 << n) if bin(x).count("1") <= r]


def check(kind, n, code, r=1):
    """Return (ok, message). code is a list of ints (may contain bad values)."""
    if kind not in KINDS:
        return False, "unknown kind %r" % kind
    if n < 0:
        return False, "n must be >= 0"
    if r < 1:
        return False, "r must be >= 1"
    if kind in ("lid", "lld") and r != 1:
        return False, "kind %s only supported for r=1" % kind
    N = 1 << n
    seen = set()
    for x in code:
        if not (0 <= x < N):
            return False, "vertex %d out of range [0, %d)" % (x, N)
        if x in seen:
            return False, "duplicate vertex %d" % x
        seen.add(x)
    C = frozenset(code)

    offs = ball_offsets(n, r)
    I = [frozenset(u ^ x for x in offs if (u ^ x) in C) for u in range(N)]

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
    msg = "VALID %s n=%d size=%d" % (kind, n, len(C))
    if r != 1:
        msg += " r=%d" % r
    return True, msg


def _fast_ok(kind, balls, cmask):
    """Second, bitmask-based implementation of id/ld (used by the selftest search)."""
    seen = set()
    for u, b in enumerate(balls):
        s = b & cmask
        if not s:
            return False
        if kind == "ld" and (cmask >> u) & 1:
            continue
        if s in seen:
            return False
        seen.add(s)
    return True


def min_code_size(kind, n, r, kmax):
    """Exhaustive minimum size of a kind-code (id/ld) of radius r in Q_n, searching
    sizes 1..kmax. WLOG 0 is a codeword (Q_n is vertex-transitive: translating a
    code by any vector preserves id/ld). Returns (size, code) or (None, None)."""
    from itertools import combinations
    N = 1 << n
    offs = ball_offsets(n, r)
    balls = []
    for u in range(N):
        b = 0
        for x in offs:
            b |= 1 << (u ^ x)
        balls.append(b)
    for k in range(1, kmax + 1):
        for rest in combinations(range(1, N), k - 1):
            cmask = 1
            for v in rest:
                cmask |= 1 << v
            if _fast_ok(kind, balls, cmask):
                return k, [0] + list(rest)
    return None, None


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
        # ---- radius r cases (5th field = r) ----
        # Q_2, r=2: B_2(u) = all 4 vertices, so every I(u) = C -> never id; ld only if
        # at most one non-codeword.
        ("id", 2, [0, 1, 2, 3], False, 2),
        ("ld", 2, [0, 1, 2], True, 2),
        ("ld", 2, [0, 1], False, 2),
        # Q_3, r=2: B_2(u) = V \ {~u} (~ = complement). I(u) = C \ {~u}.
        # C = V \ {0}: I(7) = C, I(u) = C \ {~u} for u != 7: all distinct -> id.
        ("id", 3, [1, 2, 3, 4, 5, 6, 7], True, 2),
        # C = V \ {0, 1}: I(7) = I(6) = C -> not id.  Hence M_2(3) = 7 (any code of size
        # <= 6 misses two vertices x, y and then I(~x) = I(~y) = C).
        ("id", 3, [2, 3, 4, 5, 6, 7], False, 2),
        # ld in Q_3 r=2: non-codewords 0,1 have I(0) = C\{7}, I(1) = C\{6}, distinct.
        ("ld", 3, [2, 3, 4, 5, 6, 7], True, 2),
        # Q_3, r=3: every ball is V -> I(u) = C for all u.
        ("id", 3, list(range(8)), False, 3),
        ("cover", 3, [5], True, 3),
        ("cover", 3, [0], False, 2),   # ~0 = 7 is at distance 3
        # local kinds rejected for r != 1
        ("lid", 3, [0, 7], False, 2),
        ("id", 3, [0, 7], False, 0),
    ]
    bad = 0
    for case in cases:
        kind, n, code, expect = case[:4]
        r = case[4] if len(case) > 4 else 1
        ok, msg = check(kind, n, code, r)
        status = "ok  " if ok == expect else "FAIL"
        if ok != expect:
            bad += 1
        print("%s %-5s Q_%d r=%d %-24s expect=%-5s got=%-5s %s"
              % (status, kind, n, r, code, expect, ok, msg))
    total = len(cases)

    # Exhaustive minimum-size searches. Each found code is re-checked with check()
    # (independent frozenset implementation), and size k-1 is proven impossible by
    # the exhaustive search itself.
    #   M_1(3) = 4: hand-checkable. M_2(3) = 7: proven by hand above.
    #   M_1(4) = 7, M_2(4) = 6, M_2(5) = 6 are classical values; here they are
    #   re-derived by exhaustive search, not taken on trust.
    searches = [
        ("id", 3, 1, 4),
        ("id", 3, 2, 7),
        ("id", 4, 1, 7),
        ("id", 4, 2, 6),
        ("id", 5, 2, 6),
    ]
    for kind, n, r, expect in searches:
        total += 1
        k, code = min_code_size(kind, n, r, expect)
        good = k == expect and check(kind, n, code, r)[0]
        if not good:
            bad += 1
        print("%s min %s Q_%d r=%d: expect=%d got=%s code=%s"
              % ("ok  " if good else "FAIL", kind, n, r, expect, k, code))

    # Cross-check the two implementations on random codes for r = 1, 2, 3.
    import random
    rng = random.Random(12345)
    mism = 0
    trials = 0
    for n in (3, 4, 5, 6):
        for r in (1, 2, 3):
            if r > n:
                continue
            N = 1 << n
            offs = ball_offsets(n, r)
            balls = [sum(1 << (u ^ x) for x in offs) for u in range(N)]
            for _ in range(200):
                code = rng.sample(range(N), rng.randint(1, N))
                cmask = sum(1 << v for v in code)
                for kind in ("id", "ld"):
                    trials += 1
                    if check(kind, n, code, r)[0] != _fast_ok(kind, balls, cmask):
                        mism += 1
    total += 1
    if mism:
        bad += 1
    print("%s cross-check frozenset vs bitmask: %d trials, %d mismatches"
          % ("ok  " if mism == 0 else "FAIL", trials, mism))

    print("selftest: %d/%d passed" % (total - bad, total))
    return 0 if bad == 0 else 1


def main(argv):
    if len(argv) == 2 and argv[1] == "selftest":
        return selftest()
    if len(argv) not in (4, 5):
        print("usage: verify.py KIND n FILE [r] | verify.py selftest", file=sys.stderr)
        return 2
    kind = argv[1]
    try:
        n = int(argv[2])
    except ValueError:
        print("INVALID bad n %r" % argv[2])
        return 1
    r = 1
    if len(argv) == 5:
        try:
            r = int(argv[4])
        except ValueError:
            print("INVALID bad r %r" % argv[4])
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
    ok, msg = check(kind, n, code, r)
    print(msg if ok else "INVALID " + msg)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
