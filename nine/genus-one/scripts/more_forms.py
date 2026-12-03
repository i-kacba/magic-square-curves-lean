"""Pole vectors and webs of the other one-dimensional spaces of low-degree differentials.

usage:  sage-python more_forms.py        (exact reconstruction + checks; a few minutes)

For every character orbit of section 6 of REPORT.md whose space of sections over V minus the
nodes is one-dimensional (degrees 4 and 5, twist 0), this prints

  * the order along the exceptional curves over each of the eight triple points
    (negative = pole), verified symbolically for the reconstructed form;
  * the restriction of the numerator to the tangent line b = p*a - u, factored: if its moving
    part is linear in a, the web is the dual of a foliation of the dual plane (as for omega_3,
    omega_4), and the foliation  alpha(p,u) du + beta(p,u) dp = 0  is printed.

By Proposition 3.3 a form with orders o_P kills the curves of genus <= 1 with
sum_P (-o_P) m_P < 0.  Output is also stored in ../data/more_forms.json.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, PolynomialRing, factor, gcd  # noqa: E402
from symdiff import GRID_LINES, exact_kernel, triple_point  # noqa: E402
from explicit_forms import R, node_orders, poly_dump, to_poly, verify_form  # noqa: E402

CASES = [
    (4, ((-1, -1), (0, 0))),
    (4, ((-1, -1), (1, 1))),
    (4, ((-1, 0), (0, 0))),
    (5, ((-1, -1), (1, 1))),
    (5, ((-1, 0), (0, -1))),
    (5, ((-1, 0), (1, 0))),
    (5, ((-1, -1), (-1, 0), (-1, 1), (0, 0))),
]
TYPE = {"(0, -2, 0)": "A", "(0, 0, 2)": "A", "(0, -2, 2)": "B", "(0, 2, 2)": "B"}

if __name__ == "__main__":
    S = PolynomialRing(QQ, "a,p,u")
    a, p, u = S.gens()
    out = []
    for m, T in CASES:
        pr, ker = exact_kernel(m, 0, T)
        assert len(ker) == 1, (m, T, len(ker))
        P = to_poly(ker[0])
        P = P / gcd(P.coefficients())
        orders = node_orders(m, 0, T)
        assert verify_form(P, m, 0, T, {g: orders[str(triple_point(g))] for g in GRID_LINES})
        F = P(1, a, a * p - u, u, -p, 1)
        fac = factor(F)
        moving = [(g, e) for g, e in fac if g.degree(a) > 0 and (g.degree(p) > 0 or g.degree(u) > 0)
                  and g not in (a * p - u - 1, a * p - u + 1, a * p - u, -a * p + u - 1, -a * p + u + 1, -a * p + u)]
        print("m=%d T=%s  numerator bidegree (%d,%d), %d monomials" % (m, list(T), pr.a, m, len(P.monomials())))
        print("   orders by triple point:", {k + ":" + TYPE.get(k, "O"): v for k, v in orders.items()})
        print("   on the tangent line:", fac)
        for g, e in moving:
            if g.degree(a) == 1:
                print("   moving factor linear in a: foliation (%s) du + (%s) dp = 0   [multiplicity %d]"
                      % (factor(g.coefficient({a: 1})), factor(g.coefficient({a: 0})), e))
            else:
                print("   moving factor of degree %d in a (multiplicity %d)" % (g.degree(a), e))
        out.append({"m": m, "T": [list(c) for c in T], "numerator": poly_dump(P),
                    "orders": orders, "tangent_line_restriction": str(fac)})
        sys.stdout.flush()
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "more_forms.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=0)
    print("written", os.path.normpath(path))
