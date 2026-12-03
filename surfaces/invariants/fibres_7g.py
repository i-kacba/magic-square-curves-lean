"""Are the genus-one curves with Y^2 = 0 of the catalogue fibres of quadric (genus-5) fibrations?
(PART5.md section 2; same mechanism as exotic/second/scripts/case_7h.py.)

For a conic C whose lift Y has Y^2 = 0: let T be the cells tangent to C.  If T contains four cells with no
collinear triple, the linear relation sum_{c in T4} lam_c l_c = 0 gives the rank-4 quadric
sum lam_c x_c^2 = 0 containing X_A.  Projection to the four T4-coordinates is a morphism onto that smooth
quadric (four cell lines have no common point), and its two rulings give fibrations F1, F2 with
F1 + F2 = K, F_i^2 = 0, K.F_i = F1.F2 = 8.  On Y each T4-coordinate is a constant times a linear form in the
parameter, so Y maps into a line of the quadric, i.e. into a fibre of one ruling.  Since Y^2 = 0, Zariski's
lemma makes Y a rational multiple of that fibre; K.Y = 8 = K.F gives Y = F: a full fibre.
The rulings are defined over Q(sqrt(prod lam)).

  python surfaces/invariants/fibres_7g.py
"""
import json
import os
from itertools import combinations

import sympy as sp

from curve_catalogue import conic_matrix, is_zero

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def main():
    cat = json.load(open(os.path.join(HERE, "curve_catalogue.json")))["curves"]
    census = json.load(open(os.path.join(ROOT, "search", "low-degree", "census.json")))["records"]
    out = []
    for x in cat:
        if x["source"] != "census" or x["Y^2"] != 0:
            continue
        rec = next(r for r in census if r["k"] == 7 and r["cells"] == x["cells"] and
                   (r.get("equation") == x["curve"] or
                    ("conic_matrix_exact" in r and str(r["conic_matrix_exact"]) in x["curve"])))
        A = [tuple(c) for c in rec["cells"]]
        M = conic_matrix(rec)
        adj = M.adjugate()
        T = [c for c in A if is_zero((sp.Matrix([1, c[0], c[1]]).T * adj * sp.Matrix([1, c[0], c[1]]))[0])]
        V = lambda c: (1, c[0], c[1])
        good = [T4 for T4 in combinations(T, 4)
                if all(sp.Matrix([V(a), V(b), V(c)]).det() != 0 for a, b, c in combinations(T4, 3))]
        res = {"configuration": x["configuration"], "field": x["field"], "tangent_cells": [list(c) for c in T],
               "K.Y": x["K.Y"], "Y^2": x["Y^2"]}
        if good:
            T4 = good[0]
            lam = sp.Matrix([V(c) for c in T4]).T.nullspace()[0]
            lam = lam * sp.lcm([sp.Rational(v).q for v in lam])
            prod = sp.prod(lam)
            res.update({"quadric_cells": [list(c) for c in T4], "lambda": [str(v) for v in lam],
                        "prod_lambda": str(prod), "full_fibre": True})
        else:
            res["full_fibre"] = None
        out.append(res)
        print(res)
    json.dump(out, open(os.path.join(HERE, "fibres_7g.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
