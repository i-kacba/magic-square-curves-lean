"""Scan all characters: dimension bounds (mod p) of the chi_T-eigen symmetric m-differentials regular on the resolution
of X_A, for the named configurations (7a..7h, 8a..8c, 9a) and degrees m.

Usage: python3 -B scan.py "7a 7b ... 8c" "2 3 4 5 6" [out.json] [log|twist=j]
Writes one JSON record per (configuration, m, character orbit) and prints a summary per (configuration, m).
With the last argument `log`, logarithmic poles are allowed along the released lines (REPORT.md section 6); then
only codimension-1 and node conditions are imposed, which bounds the logarithmic space from above.
With `twist=j`, the forms are twisted by O(-j h) (h the pull-back of a line): the weight a drops by j.
"""
import json
import sys
import time

from symdiff import P_DEFAULT, Problem, character_orbits, degree_a, load_configurations, solve


def run(names, ms, p=P_DEFAULT, out=None, log=False, twist=0):
    conf = load_configurations()
    conf["9a"] = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    records = []
    for name in names:
        A = conf[name]
        logD = tuple(sorted(set(conf["9a"]) - set(A))) if log else ()
        orbs = character_orbits(A)
        for m in ms:
            t0 = time.time()
            by_a = {}
            for T, size in orbs:
                by_a.setdefault(degree_a(A, T, m, logD) - twist, []).append((T, size))
            tot_lines = tot_reg = 0
            nonzero = []
            for a, lst in sorted(by_a.items()):
                if a < 0:
                    for T, size in lst:
                        records.append({"config": name, "m": m, "T": [list(c) for c in T], "orbit": size, "a": a,
                                        "unknowns": 0, "d_lines": 0, "d_regular": 0})
                    continue
                prob = Problem(A, m, a, p, logD)
                for T, size in lst:
                    dl, dr, _ = solve(prob, A, T, m, p, logD=logD)
                    records.append({"config": name, "m": m, "T": [list(c) for c in T], "orbit": size, "a": a,
                                    "unknowns": len(prob.mons), "d_lines": dl, "d_regular": dr})
                    tot_lines += dl * size
                    tot_reg += dr * size
                    if dr:
                        nonzero.append((T, size, dr))
            print(f"{name} m={m}: characters {sum(s for _, s in orbs)} in {len(orbs)} orbits; "
                  f"sum d_lines = {tot_lines}, sum d_regular = {tot_reg}"
                  + (f"; NON-ZERO: {nonzero}" if nonzero else "") + f"  [{time.time() - t0:.0f} s]", flush=True)
            if out:
                with open(out, "w") as fh:
                    json.dump({"prime": p, "records": records}, fh, indent=0)
    return records


if __name__ == "__main__":
    names = sys.argv[1].split()
    ms = [int(v) for v in sys.argv[2].split()]
    out = sys.argv[3] if len(sys.argv) > 3 else None
    opt = sys.argv[4] if len(sys.argv) > 4 else ""
    run(names, ms, out=out, log=(opt == "log"), twist=int(opt[6:]) if opt.startswith("twist=") else 0)
