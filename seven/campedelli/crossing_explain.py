"""Proposition 4 check: obstruction constants read off at crossing points.

For every curve of reconcile.py (rational normalisation P^1, parametrisation F) and its configuration A:
find the rational parameter values over crossing points P0 of the lines of A (points on >= 2 lines of A),
and for every T in N avoiding the cells that vanish at P0 compare kappa(T) with prod_{c in T} l_c(P0).
Proposition 4 says they agree.  Report, per curve, whether kappa is already non-trivial on
N cap E_{A - Z(P0)} for some crossing point P0 on the curve ("explained by P0").
Also: the class vector of every crossing point of every configuration (none is trivial).
Output: crossing_explain.json and stdout.  Exact.
"""
import json
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campedelli import CELLS, mask, cells_of, config_name, load_configurations  # noqa: E402
from curvetwist import analyse, sqfree, t, u  # noqa: E402
from local import crossing_points  # noqa: E402
from reconcile import census_curves, quotient_curves, carlson_curves  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def params_over(F, Q):
    """Rational (t : u) with F(t, u) proportional to Q."""
    eqs = [sp.expand(F[i] * Q[j] - F[j] * Q[i]) for i in range(3) for j in range(i + 1, 3)]
    g = eqs[0]
    for e in eqs[1:]:
        g = sp.gcd(g, e)
    out = []
    if g == 0:
        return out
    for fac, _ in sp.factor_list(g, t, u)[1]:
        P = sp.Poly(fac, t, u)
        if P.total_degree() == 1:
            a, b = P.coeff_monomial(t), P.coeff_monomial(u)
            out.append((-b, a))  # a t + b u = 0  ->  (t : u) = (-b : a)
    return out


def main():
    curves = census_curves() + quotient_curves() + carlson_curves()
    res = []
    seen = set()
    for cv in curves:
        A = cv["A"]
        r = analyse(A, cv["F"], cv.get("cell_line"))
        if not (0 <= r["genus"] <= 1) or not [v for v in r["kappa"].values() if v != 1]:
            continue
        key = (config_name(A), str(cv["equation"]), tuple(A))
        if key in seen:
            continue
        seen.add(key)
        explained_by = []
        agree = True
        for Q, through in crossing_points([c for c in A if c != cv.get("cell_line")]).items():
            for (tt, uu) in params_over(cv["F"], Q):
                Z = mask([c for c in A if Q[0] + c[0] * Q[1] + c[1] * Q[2] == 0])
                vals = {c: Q[0] + c[0] * Q[1] + c[1] * Q[2] for c in A}
                bad = {}
                for T in r["N"]:
                    if T & Z:
                        continue
                    pr = 1
                    for c in cells_of(T):
                        pr *= vals[c]
                    if sqfree(pr) != r["kappa"][T]:
                        agree = False
                    if r["kappa"][T] != 1:
                        bad[T] = r["kappa"][T]
                if bad:
                    explained_by.append({"P0": Q, "cells_through": [list(c) for c in through],
                                         "kappa_seen": sorted(set(bad.values()))})
        res.append({"config": key[0], "source": cv["source"], "curve": cv["curve"], "equation": str(cv["equation"]),
                    "genus": r["genus"], "kappa": sorted({v for v in r["kappa"].values() if v != 1}),
                    "crossing_points_explaining": explained_by, "evaluation_agrees": agree})
        print(f"{key[0]} {cv['source']:14s} {cv['curve']:8s} {str(cv['equation'])[:44]:44s} g={r['genus']} "
              f"kappa={res[-1]['kappa']} explained at {len(explained_by)} crossing point(s) "
              f"{[e['P0'] for e in explained_by][:3]} agree={agree}", flush=True)
    # crossing points of every configuration: class vectors
    cps = {}
    for name, conf in sorted(load_configurations(7).items()):
        A = [tuple(c) for c in conf["cells"]]
        rows = []
        for Q, th in sorted(crossing_points(A).items()):
            vals = [Q[0] + c[0] * Q[1] + c[1] * Q[2] for c in A]
            nz = [v for v in vals if v != 0]
            rows.append({"P0": Q, "lines": len(th), "values": vals,
                         "trivial": all(sqfree(v * nz[0]) == 1 for v in nz)})
        cps[name] = rows
        assert not any(x["trivial"] for x in rows)
    n_expl = sum(1 for x in res if x["crossing_points_explaining"])
    print(f"curves with non-trivial kappa: {len(res)}; explained at a crossing point: {n_expl}; "
          f"evaluation always agrees: {all(x['evaluation_agrees'] for x in res)}; "
          f"no crossing point of any configuration has a trivial class vector")
    with open(os.path.join(HERE, "crossing_explain.json"), "w") as f:
        json.dump({"curves": res, "crossing_points": cps}, f, indent=0, default=list)


if __name__ == "__main__":
    main()
