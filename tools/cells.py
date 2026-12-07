#!/usr/bin/env python3
"""Build cells.json: open cells (lower < upper) of Keri's binary, ternary and mixed tables
that fit the search engine (space <= 2^25 words, ball <= 2^20 patterns)."""
import csv, json, math, sys
from math import comb
out = []
def ball(rad, R):
    # number of words within distance R: coefficient extraction over coordinates
    poly = [1]
    for q in rad:
        new = [0]*(len(poly)+1)
        for i,c in enumerate(poly):
            new[i] += c; new[i+1] += c*(q-1)
        poly = new
    return sum(poly[:R+1])
for fn, kind in [("data/keri_keri_binary.csv","2"),("data/keri_keri_ternary.csv","3"),("data/keri_keri_mixed_ternary_binary.csv","mix")]:
    for r in csv.DictReader(open(fn)):
        lo, up = int(r["lower"]), int(r["upper"])
        if lo >= up: continue
        R = int(r["R"])
        if kind == "mix":
            t, b = int(r["t"]), int(r["b"])
            rad = [3]*t + [2]*b; name = f"K32({t},{b},{R})"
        else:
            n = int(r["n"]); rad = [int(kind)]*n; name = f"K{kind}({n},{R})"
        N = math.prod(rad); B = ball(rad, R)
        if N > 2**25 or B > 2**20: continue
        out.append(dict(name=name, radices=",".join(map(str,rad)), R=R, lower=lo, upper=up, N=N, ball=B,
                        upper_ref=r["upper_ref"]))
json.dump(out, open("cells.json","w"), indent=0)
print(len(out), "cells;", sum(1 for c in out if c['name'].startswith('K2(')), "binary;", sum(1 for c in out if c['name'].startswith('K3(')), "ternary;", sum(1 for c in out if c['name'].startswith('K32')), "mixed")
