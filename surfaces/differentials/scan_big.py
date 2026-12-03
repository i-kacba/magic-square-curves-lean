"""Resumable scan for higher m with symdiff_big.py: one output file per (configuration, m, character batch).

Usage: python3 -B scan_big.py CONFIG M [BATCH NBATCHES]     e.g.  scan_big.py 7a 9      scan_big.py 8c 10 0 2
Writes out/scan_<config>_m<M>[_b<BATCH>of<N>].json; skips work already present in that file.
"""
import json
import os
import sys
import time

from symdiff import P_DEFAULT, character_orbits, degree_a, load_configurations
from symdiff_big import BigProblem, solve_big

name, m = sys.argv[1], int(sys.argv[2])
batch, nb = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
p = P_DEFAULT
conf = load_configurations()
conf["9a"] = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
A = conf[name]
orbs = character_orbits(A)
orbs = [o for k, o in enumerate(orbs) if k % nb == batch]
os.makedirs("out", exist_ok=True)
fn = f"out/scan_{name}_m{m}" + (f"_b{batch}of{nb}" if nb > 1 else "") + ".json"
done = json.load(open(fn)) if os.path.exists(fn) else {"prime": p, "records": []}
have = {tuple(map(tuple, r["T"])) for r in done["records"]}
by_a = {}
for T, size in orbs:
    if T not in have:
        by_a.setdefault(degree_a(A, T, m), []).append((T, size))
t0 = time.time()
for a, lst in sorted(by_a.items()):
    if a < 0:
        for T, size in lst:
            done["records"].append({"config": name, "m": m, "T": [list(c) for c in T], "orbit": size, "a": a,
                                    "unknowns": 0, "d_lines": 0, "d_regular": 0})
        continue
    prob = BigProblem(A, m, a, p)
    for T, size in lst:
        dl, dr, _ = solve_big(prob, T, m)
        done["records"].append({"config": name, "m": m, "T": [list(c) for c in T], "orbit": size, "a": a,
                                "unknowns": len(prob.mons), "d_lines": dl, "d_regular": dr})
        json.dump(done, open(fn, "w"), indent=0)
    print(f"  a={a}: {len(lst)} characters done [{time.time() - t0:.0f} s]", flush=True)
json.dump(done, open(fn, "w"), indent=0)
recs = [r for r in done["records"]]
print(f"{name} m={m} batch {batch}/{nb}: orbits {len(recs)}; sum d_lines = {sum(r['d_lines'] * r['orbit'] for r in recs)}, "
      f"sum d_regular = {sum(r['d_regular'] * r['orbit'] for r in recs)}; non-zero: "
      f"{[(r['T'], r['d_lines'], r['d_regular']) for r in recs if r['d_lines']]}  [{time.time() - t0:.0f} s]", flush=True)
