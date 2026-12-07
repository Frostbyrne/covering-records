#!/usr/bin/env python3
"""Run one shard of the sweep: python3 tools/run_shard.py SHARD NSHARDS TOTAL_SECONDS [PROCS] [CELLS_JSON]
Cells with index % NSHARDS == SHARD are searched (descending from the table's upper bound
toward the lower bound), PROCS at a time. Found codes go to out/<name>.M<size>."""
import json, os, subprocess, sys, concurrent.futures as cf, re, time
shard, nsh, total = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
procs = int(sys.argv[4]) if len(sys.argv) > 4 else 4
cells = json.load(open(sys.argv[5] if len(sys.argv) > 5 else "cells.json"))
mine = [c for i, c in enumerate(cells) if i % nsh == shard]
os.makedirs("out", exist_ok=True); os.makedirs("logs", exist_ok=True)
per = total * procs / max(1, len(mine))
def safe(name): return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")
def run(c):
    K = int(min(64, max(8, 200000 // c["ball"])))
    start = c.get("start", c["upper"] + max(1, c["upper"] // 12))
    seed = c.get("seed", 1000 * shard + 7)
    pre = f"out/{safe(c['name'])}"
    cmd = ["./cov", c["radices"], str(c["R"]), str(start), str(seed), str(per), pre, str(K), str(c["lower"])]
    t = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    found = [int(m) for m in re.findall(r"FOUND M=(\d+)", p.stdout)]
    best = min(found) if found else None
    line = f"{c['name']} upper={c['upper']} lower={c['lower']} best={best} t={time.time()-t:.0f} {'IMPROVED' if best is not None and best < c['upper'] else ''}"
    open(f"logs/{safe(c['name'])}.log", "w").write(p.stdout + p.stderr[-4000:])
    # keep only the smallest code file
    for m in found:
        if m != best:
            try: os.remove(f"{pre}.M{m}")
            except FileNotFoundError: pass
    print(line, flush=True)
    return line
with cf.ThreadPoolExecutor(procs) as ex:
    res = list(ex.map(run, mine))
open(f"summary_{shard}.txt", "w").write("\n".join(res) + "\n")
