"""Task 2: twist classes of the known rational curves of genus <= 1 on the seven-square surfaces.

Sources (all read from the repository):
  * search/low-degree/census.json: every k = 7 record defined over Q with a parametrisation (lines, conics);
  * surfaces/quotients: the quartic of Theorem 7 (configuration A2 = 7d) and the quintic of Section 4.1;
  * carlson/v7_lifts_7_8.py: the rational leaves of Carlson's web (S = 0, D = 0, Gamma_+-, the nine cell
    lines) on every seven-cell configuration.
For each (curve, A) with a lift of genus <= 1 and each admissible Fano structure L on A, decide whether the
lift descends to a curve over Q on the Campedelli quotient S_A^L, and if so its twist class.
The genus-one quartic Phi of the census (not rational) is treated in phi_twist.sage.

Output: reconcile.json and a summary on stdout.  Exact.  Run from the repository root:
    .venv/bin/python seven/campedelli/reconcile.py
"""
import json
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campedelli import (CELLS, ROOT, mask, cells_of, config_name, load_configurations,  # noqa: E402
                        admissible_structures, BROKEN_DIAGONALS, COLLINEAR_TRIPLES)
from curvetwist import analyse, twist_analysis, delta_decomposition, primes_of, sqfree, t, u  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def census_curves():
    with open(os.path.join(ROOT, "search", "low-degree", "census.json")) as f:
        recs = json.load(f)["records"]
    out = []
    for r in recs:
        if r["k"] != 7 or r["curve_field"] != "Q" or not r.get("param"):
            continue
        if r.get("param_vars") not in (None, ["t", "u"]):
            raise ValueError(r["param_vars"])
        F = tuple(sp.sympify(x, locals={"t": t, "u": u}) for x in r["param"])
        out.append({"source": "census", "curve": r["curve_type"], "equation": r["equation"],
                    "A": [tuple(c) for c in r["cells"]], "F": F,
                    "census": {"B": r["B"], "r": r["r"], "genus": r["genus"],
                               "relations": r.get("relations", []), "degenerate": r.get("degenerate", [])}})
    return out


def R2(x):
    return (x**2 + 1)**2 / (4 * x * (x**2 - 1))


def homog(exprs):
    """(m, S, D) rational functions of t -> coprime binary forms in (t, u)."""
    exprs = [sp.cancel(e) for e in exprs]
    den = sp.lcm([sp.fraction(e)[1] for e in exprs])
    pol = [sp.expand(sp.cancel(e * den)) for e in exprs]
    g = sp.gcd_list(pol)
    pol = [sp.cancel(p / g) for p in pol]
    deg = max(sp.Poly(p, t).degree() for p in pol)
    return tuple(sp.expand(u**deg * p.subs(t, t / u)) for p in pol)


def quotient_curves():
    A2 = [c for c in CELLS if c not in [(1, -1), (1, 1)]]
    X = t
    # Theorem 7: (m, S, D) = (X, X - X', 1), X' = -R2(X)
    quartic = homog([X, X + R2(X), sp.Integer(1)])
    # Section 4.1 quintic X (X'^2+1)^2 = 4 X'(X'^2-1): X = 1/R2(X'), X' = t; m = X, S = X - X'
    quintic = homog([1 / R2(t), 1 / R2(t) - t, sp.Integer(1)])
    return [{"source": "quotients Thm 7", "curve": "quartic Gamma_A2", "equation":
             "D^4 + 4D^2 S m - 2D^2 m^2 - 4S m^3 + 5m^4 = 0", "A": A2, "F": quartic},
            {"source": "quotients 4.1", "curve": "quintic", "equation": "X(X'^2+1)^2 = 4X'(X'^2-1), X = m/D, X' = (m-S)/D",
             "A": A2, "F": quintic}]


def carlson_curves():
    """Rational leaves of the web, over Q, against every seven-cell configuration representative and its orbit
    images are not needed (symmetries act on everything consistently)."""
    leaves = [("S=0", (t, 0 * t, u)), ("D=0", (t, u, 0 * t)),
              ("Gamma_+", (2 * (u**2 - u * t + t**2), 2 * u**2 - 2 * t * u - t**2, u**2 - 4 * t * u + t**2)),
              ("Gamma_-", (2 * (u**2 + u * t + t**2), 2 * u**2 + 2 * t * u - t**2, -(u**2 + 4 * t * u + t**2)))]
    for c in CELLS:
        ns = sp.Matrix([[1, c[0], c[1]]]).nullspace()
        leaves.append((f"cell{c}", tuple(sp.expand(ns[0][k] * t + ns[1][k] * u) for k in range(3)), c))
    out = []
    confs = load_configurations(7)
    for name in sorted(confs):
        for orb in confs[name]["orbit"]:
            A = [tuple(c) for c in orb]
            for lab, *rest in leaves:
                F = rest[0]
                cl = rest[1] if len(rest) > 1 else None
                out.append({"source": "carlson web", "curve": lab, "equation": lab, "A": A,
                            "F": tuple(sp.expand(x) for x in F), "cell_line": cl if (cl in A) else None,
                            "free_cell_line": cl if (cl is not None and cl not in A) else None})
    return out


def fmt_cells(m):
    return "{" + ",".join(f"({a},{b})" for a, b in cells_of(m)) + "}"


def main():
    curves = census_curves() + quotient_curves() + carlson_curves()
    results = []
    seen_carlson = set()
    for cv in curves:
        A = cv["A"]
        res = analyse(A, cv["F"], cv.get("cell_line"))
        if res["genus"] > 1 or res["genus"] < 0:
            continue
        name = config_name(A)
        if cv["source"] == "carlson web":
            key = (name, cv["curve"], res["B"], res["r"], tuple(sorted(set(res["kappa"].values()))))
            # keep one representative per (configuration, leaf type, data)
            if key in seen_carlson:
                continue
            seen_carlson.add(key)
        # consistency with the census record
        check = None
        if cv["source"] == "census":
            c = cv["census"]
            ok = (c["B"] == res["B"] and c["r"] == res["r"] and c["genus"] == res["genus"])
            for rel in c["relations"]:
                T = mask([tuple(x) for x in rel["cells"]])
                ok = ok and T in res["kappa"] and res["kappa"][T] == sqfree(rel["kappa"])
            check = ok
        tw = twist_analysis(A, res)
        kappa_nontriv = sorted({v for v in res["kappa"].values() if v != 1})
        entry = {"source": cv["source"], "curve": cv["curve"], "equation": cv["equation"], "config": name,
                 "A": A, "B": res["B"], "r": res["r"], "genus": res["genus"], "dimN": len(res["N"]).bit_length() - 1,
                 "kappa_values": kappa_nontriv, "census_consistent": check,
                 "degenerate": cv.get("census", {}).get("degenerate") or (["zero cell (cell line)"] if cv.get("cell_line") or cv.get("free_cell_line") else []),
                 "per_L": []}
        for e in tw:
            d = {"lines": [fmt_cells(l) for l in sorted(e["lines"])], "Q_curve": e["Q_curve"], "full": e["full"],
                 "obstruction_in_W": {fmt_cells(T): v for T, v in e["obstruction_in_W"].items()}}
            if "delta" in e:
                dec = delta_decomposition(A, e["lines"], e["delta"])
                d["delta"] = {f"({a},{b})": e["delta"][(a, b)] for (a, b) in A}
                d["h"] = {str(p): (fmt_cells(l) if l else "0") for p, l in dec.items()}
            entry["per_L"].append(d)
        results.append(entry)
    with open(os.path.join(HERE, "reconcile.json"), "w") as f:
        json.dump(results, f, indent=1, default=str)
    # summary
    for e in results:
        nL = len(e["per_L"])
        q = [x for x in e["per_L"] if x["Q_curve"]]
        qfull = [x for x in q if x["full"]]
        trivial = [x for x in qfull if all(v == 1 for v in x["delta"].values())]
        assert all("delta" in x for x in qfull)
        primes = sorted({p for x in qfull for v in x["delta"].values() for p in primes_of(v)})
        print(f"{e['config']} {e['source']:14s} {e['curve']:6s} {str(e['equation'])[:44]:44s} g={e['genus']} B={e['B']} r={e['r']} "
              f"kappa={e['kappa_values']} cons={e['census_consistent']} | Q-curve on {len(q)}/{nL} S^L "
              f"(full {len(qfull)}), primes in delta: {primes}, trivial delta: {len(trivial)}"
              + ("  DEGENERATE" if e["degenerate"] else ""))


if __name__ == "__main__":
    main()
