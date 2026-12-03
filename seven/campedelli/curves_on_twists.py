"""Which locally soluble twists carry which known curves of genus <= 1 (task 2 table).

Every curve of reconcile.py (census lines and conics over Q, the quartic and quintic of the quotients
track, the rational leaves of Carlson's web) is moved by a board symmetry to the canonical representative
of its configuration (surfaces/invariants/configurations.json), its lift data (N, kappa) is recomputed
there, and it is attached to every twist d (twists.json) with d|_N = kappa: exactly the twists X_A^d that
contain a component of its lift.  A curve on X_A^d with a rational point forces d to be locally soluble;
for each (curve, soluble twist) the script also searches rational points of the lift by sampling the
parametrisation (|t|, |u| <= 40).  Output: curves_on_twists.json, summary on stdout.  Exact.
"""
import json
import math
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campedelli import CELLS, SYMMETRIES, mask, cells_of, load_configurations  # noqa: E402
from curvetwist import analyse, t, u  # noqa: E402
from reconcile import census_curves, quotient_curves, carlson_curves  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def sqf(n):
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


def to_canonical(A, F, cell_line, canonA):
    """Find a board symmetry g with g(A) = canonA; transform the parametrisation accordingly."""
    for g in SYMMETRIES:
        if mask([g(*c) for c in A]) == mask(canonA):
            # g is linear on (i, j): columns g(1,0), g(0,1)
            e1, e2 = g(1, 0), g(0, 1)
            # l_{g(c)}(P') = l_c(P) with (S', D') = M (S, D), M = [[e1, e2]] as columns
            S2 = e1[0] * F[1] + e2[0] * F[2]
            D2 = e1[1] * F[1] + e2[1] * F[2]
            cl = g(*cell_line) if cell_line else None
            return (F[0], sp.expand(S2), sp.expand(D2)), cl
    raise ValueError


def main():
    confs = load_configurations(7)
    tw = json.load(open(os.path.join(HERE, "twists.json")))
    curves = census_curves() + quotient_curves() + carlson_curves()
    seen = set()
    out = {name: [] for name in confs}
    for cv in curves:
        from campedelli import config_name
        name = config_name(cv["A"])
        canonA = [tuple(c) for c in tw[name]["A"]]
        F, cl = to_canonical(cv["A"], cv["F"], cv.get("cell_line") or cv.get("free_cell_line"), canonA)
        cell_line = cl if (cl is not None and cl in canonA) else None
        res = analyse(canonA, F, cell_line)
        if not (0 <= res["genus"] <= 1):
            continue
        key = (name, tuple(str(x) for x in F))
        if key in seen:
            continue
        seen.add(key)
        # verify: invariance of (B, r, genus) under the symmetry
        res0 = analyse(cv["A"], cv["F"], cv.get("cell_line"))
        assert (res0["B"], res0["r"], res0["genus"]) == (res["B"], res["r"], res["genus"])
        idx = {c: k for k, c in enumerate(canonA)}
        on = []
        Ffun = [sp.lambdify((t, u), f) for f in F]
        for code, _nL, fails in tw[name]["all_twists"]:
            d = [int(code[k:k + 2]) for k in range(0, len(code), 2)]
            row = {"d": d, "soluble": fails == ""}
            ok = True
            for T in res["N"]:
                prod = 1
                for c in cells_of(T):
                    prod *= d[idx[c]]
                if sqf(prod) != res["kappa"][T]:
                    ok = False
                    break
            if not ok:
                continue
            entry = {"d": d, "soluble": row["soluble"], "points": []}
            if row["soluble"]:
                for tt in range(-40, 41):
                    for uu in range(0, 41):
                        if math.gcd(tt, uu) != 1 or (uu == 0 and tt != 1):
                            continue
                        P = [int(f(tt, uu)) for f in Ffun]
                        g = math.gcd(math.gcd(P[0], P[1]), P[2])
                        if g == 0:
                            continue
                        P = [x // g for x in P]
                        vals = [P[0] + c[0] * P[1] + c[1] * P[2] for c in canonA]
                        nz = [k for k, v in enumerate(vals) if v != 0]
                        if len(nz) < 6:
                            continue
                        k0 = nz[0]
                        prods = [vals[k] * d[k] * vals[k0] * d[k0] for k in nz]
                        if all(x >= 0 and math.isqrt(x) ** 2 == x for x in prods):
                            allv = [P[0] + i * P[1] + j * P[2] for (i, j) in CELLS]
                            entry["points"].append({"mSD": P, "nondegenerate": 0 not in allv and len(set(allv)) == 9})
                entry["points"] = entry["points"][:10]
            on.append(entry)
        rec = {"source": cv["source"], "curve": cv["curve"], "equation": str(cv["equation"]), "F": [str(x) for x in F],
               "cell_line": cell_line, "genus": res["genus"], "B": res["B"], "r": res["r"],
               "kappa": sorted(set(res["kappa"].values())), "twists": on}
        out[name].append(rec)
        sol = [e for e in on if e["soluble"]]
        withpts = [e for e in sol if e["points"]]
        nd = [e for e in sol if any(p["nondegenerate"] for p in e["points"])]
        print(f"{name} {cv['source']:14s} {cv['curve']:10s} {str(cv['equation'])[:40]:40s} g={res['genus']} "
              f"twists carrying it: {len(on)}, locally soluble: {len(sol)}, with sampled points: {len(withpts)}, "
              f"with non-degenerate points: {len(nd)} " + (str([e['d'] for e in nd]) if nd else ""), flush=True)
    with open(os.path.join(HERE, "curves_on_twists.json"), "w") as f:
        json.dump(out, f, indent=0, default=str)


if __name__ == "__main__":
    main()
