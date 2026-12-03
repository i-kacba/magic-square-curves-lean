"""The quartic differentials of the trivial character with zeros along exceptional curves (PART2.md, section 4).

usage:  sage-python h4_forms.py        (exact; writes ../data/h4_forms.json)

The six-dimensional space H_4 of quartic differentials over V minus the nodes (trivial character)
contains, besides omega_4, forms vanishing to order 2 along the exceptional curves over one
triple point of type A or B, or over two of type O (polevec.py 4 0).  For each of them this
script reconstructs the numerator P of bidegree (10, 4) (omega = P / prod l_c^2) over Q,
verifies (L) and the stated orders symbolically, and factors the restriction to the tangent line
b = p*a - u to find the number of moving points and the fixed cell-line factors.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, PolynomialRing, factor, gcd  # noqa: E402
from symdiff import GRID_LINES, exact_kernel, triple_point  # noqa: E402
from explicit_forms import poly_dump, to_poly, verify_form  # noqa: E402
from lowq import TYPE  # noqa: E402

BY_NAME = {TYPE[triple_point(g)]: g for g in GRID_LINES}
# name -> orders at the eight triple points (from polevec.py 4 0)
VECTORS = {
    "beta_1": {"B1": 2, "B2": 0, "A1": -2, "A2": -2, "O1": -2, "O2": -2, "O3": -2, "O4": -2},
    "alpha_1": {"A1": 2, "A2": 0, "B1": -2, "B2": -2, "O1": 0, "O2": 0, "O3": -2, "O4": -2},
    "omicron_12": {"O1": 2, "O2": 2, "O3": -2, "O4": -2, "A1": 0, "A2": 0, "B1": -2, "B2": -2},
}

if __name__ == "__main__":
    S = PolynomialRing(QQ, "a,p,u")
    a, p, u = S.gens()
    out = []
    for name, orders in VECTORS.items():
        cond = {BY_NAME[k]: v for k, v in orders.items() if v > -2}
        pr, ker = exact_kernel(4, 0, (), mu_by_line=cond)
        assert len(ker) == 1, (name, len(ker))
        P = to_poly(ker[0])
        P = P / gcd(P.coefficients())
        assert verify_form(P, 4, 0, (), {BY_NAME[k]: v for k, v in orders.items()})
        F = P(1, a, a * p - u, u, -p, 1)
        fac = factor(F)
        moving = [(g.degree(a), e) for g, e in fac if g.degree(a) > 0 and g.degree() > 1]
        print("%s: orders %s verified; %d monomials" % (name, orders, len(P.monomials())))
        print("   tangent line restriction:", str(fac)[:1500])
        print("   degrees in a of the non-linear factors (degree, multiplicity):", moving, flush=True)
        out.append({"name": name, "orders": orders, "numerator": poly_dump(P), "tangent_line": str(fac)})
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "h4_forms.json"), "w") as fh:
        json.dump(out, fh, indent=0)
