#!/usr/bin/env python3
"""Propagate upper bounds through elementary constructions and report every cell
where the result beats Kéri's table.

Spaces are (t, b, f): t ternary, b binary, f quaternary coordinates (pure tables: (0,n,0), (n,0,0), (0,0,n)).
Rules (each yields an explicit code from explicit codes, see tools/derive.py):
  1. add a coordinate of size q:          K(V+q, R)   <= q * K(V, R)
  2. add a coordinate, radius+1:          K(V+q, R+1) <= K(V, R)
  3. ternary -> binary coordinate:        K32(t-1, b+1, R) <= K32(t, b, R)   (map symbol 2 -> 1)
     quaternary -> ternary similarly.
  4. direct sum:                           K(V1+V2, R1+R2) <= K(V1,R1) * K(V2,R2)
usage: propagate.py found.json   (found.json: {"t,b,f,R": size, ...} new verified codes)
"""
import csv, json, sys, itertools

def load_tables():
    T = {}
    for fn, kind in [("data/keri_keri_binary.csv", "2"), ("data/keri_keri_ternary.csv", "3"),
                     ("data/keri_keri_mixed_ternary_binary.csv", "mix")]:
        for r in csv.DictReader(open(fn)):
            R = int(r["R"])
            if kind == "mix": key = (int(r["t"]), int(r["b"]), 0, R)
            elif kind == "2": key = (0, int(r["n"]), 0, R)
            else: key = (int(r["n"]), 0, 0, R)
            T[key] = (int(r["lower"]), int(r["upper"]))
    for c in json.load(open("cells_q4.json")):
        n = len(c["radices"].split(",")); T[(0, 0, n, c["R"])] = (c["lower"], c["upper"])
    return T

def main():
    T = load_tables()
    best = {k: v[1] for k, v in T.items()}
    how = {}
    found = {tuple(map(int, k.split(","))): v for k, v in json.load(open(sys.argv[1])).items()}
    for k, v in found.items():
        if v < best.get(k, 10**18): best[k] = v; how[k] = "found"
    keys = set(T) | set(found)
    changed = True
    while changed:
        changed = False
        cur = list(best.items())
        for (t, b, f, R), v in cur:
            cands = []
            cands.append(((t, b + 1, f, R), 2 * v)); cands.append(((t + 1, b, f, R), 3 * v)); cands.append(((t, b, f + 1, R), 4 * v))
            for dt, db, df in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                cands.append(((t + dt, b + db, f + df, R + 1), v))
            if t > 0: cands.append(((t - 1, b + 1, f, R), v))
            if f > 0: cands.append(((t + 1, b, f - 1, R), v))
            for (k2, v2) in cands:
                if k2 in keys and v2 < best.get(k2, 10**18):
                    best[k2] = v2; how[k2] = f"from {(t,b,f,R)}"; changed = True
        # direct sums among improved cells and table cells
        imp = [k for k in how]
        for k1 in imp:
            for k2, v2 in list(best.items()):
                k3 = tuple(a + c for a, c in zip(k1, k2))
                if k3 in keys and best[k1] * v2 < best.get(k3, 10**18):
                    best[k3] = best[k1] * v2; how[k3] = f"dsum {k1}+{k2}"; changed = True
    for k in sorted(how):
        if k in T and best[k] < T[k][1]:
            print(f"{k}: {T[k][1]} -> {best[k]}  (lower {T[k][0]})  {how[k]}")

if __name__ == "__main__":
    main()
