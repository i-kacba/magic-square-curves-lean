"""Common leaves of pairs of webs (PART3.md, section 1).

usage:  sage-python pair_resultants.py [PAIR ...]      PAIR in tau-beta1, tau-omicron12, beta1-beta2
        (exact; reads ../data/explicit_forms.json and ../data/h4_forms.json; writes ../data/pair_resultants.json)

Chart x0 = 1; a point of the projectivised tangent bundle is (a, p, u): the point (a, b = a p - u)
with tangent line b = p a - u.  If two differentials both vanish on a curve C over a plane curve
Gamma (not a line, not a cell line), the lift of Gamma lies in {f = 0} and {g = 0}, where f, g are
the moving parts of the two numerators on a tangent line, so the dual curve of Gamma lies in

        R(p, u) = Res_a(f, g) = 0.

The script computes R, factors it over Q, and for every factor r that is not a line tests whether
the curve r = 0 is the dual of a common leaf: on it the point of tangency is a = -r_p/r_u, and
both f and g must vanish there modulo r.  A factor irreducible over Q but reducible over the
algebraic closure is covered by the same test (the conjugate components are leaves together).

Forms:  tau (twisted quartic, Part 1, 7.1), beta_1 and omicron_12 (Part 2, 4.1), beta_2 = the
image of beta_1 under x1 -> -x1, i.e. (a, p, u) -> (-a, -p, u).
"""
import json
import os
import sys
import time

from sage.all import QQ, PolynomialRing, factor

here = os.path.dirname(os.path.abspath(__file__))
R6 = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
g6 = R6.gens()
S = PolynomialRing(QQ, "a,p,u")
a, p, u = S.gens()
T = PolynomialRing(QQ, "p,u")
pp, uu = T.gens()


def poly(lst):
    return sum(c * g6[0] ** A[0] * g6[1] ** A[1] * g6[2] ** A[2] * g6[3] ** B[0] * g6[4] ** B[1] * g6[5] ** B[2]
               for A, B, c in lst)


def moving_part(P):
    """Restriction to the tangent line with the cell-line factors removed."""
    F = S(P(1, a, a * p - u, u, -p, 1))
    for lf in (a - 1, a + 1, a * p - u - 1, a * p - u + 1, a * p - u, a,
               a + (a * p - u) - 1, a + (a * p - u) + 1, a - (a * p - u) - 1, a - (a * p - u) + 1):
        while F % lf == 0:
            F //= lf
    return F


def is_leaf(f, r):
    rp, ru = r.derivative(pp), r.derivative(uu)
    n = f.degree(a)
    num = sum(T(f.coefficient({a: k})(0, pp, uu)) * (-rp) ** k * ru ** (n - k) for k in range(n + 1))
    return num % r == 0


if __name__ == "__main__":
    e = json.load(open(os.path.join(here, "..", "data", "explicit_forms.json")))
    h4 = {r["name"]: r for r in json.load(open(os.path.join(here, "..", "data", "h4_forms.json")))}
    forms = {"tau": moving_part(poly(e["tau_P9"])),
             "beta1": moving_part(poly(h4["beta_1"]["numerator"])),
             "omicron12": moving_part(poly(h4["omicron_12"]["numerator"]))}
    forms["beta2"] = forms["beta1"](-a, -p, u)
    for k, f in forms.items():
        print("%-10s degree %d in a, total degree %d, %d terms" % (k, f.degree(a), f.degree(), len(f.monomials())))
    pairs = sys.argv[1:] or ["tau-beta1", "tau-omicron12", "beta1-beta2"]
    path = os.path.join(here, "..", "data", "pair_resultants.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for pair in pairs:
        n1, n2 = pair.split("-")
        f, g = forms[n1], forms[n2]
        t0 = time.time()
        Rr = T(f.resultant(g, a))
        assert Rr != 0
        print("\n%s: R of total degree %d, %d terms (%.0f s)" % (pair, Rr.degree(), len(Rr.monomials()), time.time() - t0),
              flush=True)
        fac = factor(Rr)
        print("   %d distinct factors (%.0f s)" % (len(fac), time.time() - t0), flush=True)
        rec = []
        for r, mult in fac:
            if r.degree() == 1:
                kind = "line of the dual plane (a pencil of lines, not a curve)"
            elif r.derivative(uu) == 0:
                kind = "p = const"
            else:
                l1, l2 = is_leaf(f, r), is_leaf(g, r)
                kind = "COMMON LEAF" if (l1 and l2) else "leaf of %s only" % n1 if l1 else \
                    "leaf of %s only" % n2 if l2 else "not a leaf of either"
            desc = str(r) if r.degree() <= 2 else "(%d terms)" % len(r.monomials())
            print("   degree %3d  mult %2d  %-55s %s" % (r.degree(), mult, kind, desc), flush=True)
            rec.append({"degree": int(r.degree()), "multiplicity": int(mult), "kind": kind,
                        "factor": str(r) if r.degree() <= 12 else None})
        out[pair] = {"degree": int(Rr.degree()), "factors": rec, "seconds": round(time.time() - t0)}
        with open(path, "w") as fh:
            json.dump(out, fh, indent=0)
