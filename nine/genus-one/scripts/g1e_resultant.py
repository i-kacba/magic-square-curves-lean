"""Resultant route for curves of genus 1 missing the nodes (PART2.md, section 3).

usage:  sage-python g1e_resultant.py [B|A]   (exact; reads ../data/explicit_forms.json and lowq_forms.json)

Chart x0 = 1, (a, b) = (x1, x2); a point of the projectivised tangent bundle is (a, p, u): the
point (a, b = a p - u) with tangent line b = p a - u, i.e. the point (p, u) of the dual plane and
the point of tangency a on that line.  Along the lift of a curve, du = a dp.

Let C be a curve of geometric genus 1 on the resolution missing every exceptional curve, with
plane image Gamma (not a cell line, not a leaf of the webs of omega_3, omega_4).  Then
  * tau vanishes on C (Theorem 7.2):                 G(a, p, u) = 0 on the lift of Gamma,
  * omega_3^4 / omega_4^3 is a non-zero constant on C:  Phi = M3^4 * prod_edge l / (F4^3 * prod_corner l).
The vector field  X = -(G_p + a G_u) d/da + G_a (d/dp + a d/du)  is tangent to {G = 0} and to
the contact distribution du = a dp, so it is tangent to the lift of every leaf of the web of tau.
Hence H = X(log Phi) * (M3 F4 prod_edge prod_corner) vanishes on the lift, and the dual curve of
Gamma lies in the plane curve  R(p, u) = Res_a(G, H) = 0.

The script computes G, H, R, factors R over Q and, for each factor r(p, u), tests whether the
curve r = 0 is the dual of an integral curve of the web of tau (G(-r_p/r_u, p, u) = 0 mod r).
"""
import json
import os
import sys
import time

from sage.all import QQ, PolynomialRing, factor

here = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(here, "..", "data", "explicit_forms.json")))
R6 = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
g6 = R6.gens()


def poly(lst):
    return sum(c * g6[0] ** A[0] * g6[1] ** A[1] * g6[2] ** A[2] * g6[3] ** B[0] * g6[4] ** B[1] * g6[5] ** B[2]
               for A, B, c in lst)


if __name__ == "__main__":
    t0 = time.time()
    S = PolynomialRing(QQ, "a,p,u")
    a, p, u = S.gens()
    b = a * p - u
    Ftau = poly(data["tau_P9"])(1, a, b, u, -p, 1)
    edge = (1 - a ** 2) * (1 - b ** 2)
    corner = (1 - (a + b) ** 2) * (1 - (a - b) ** 2)
    G = S(Ftau / edge) if (Ftau % edge == 0) else None
    if G is None:
        G = S(Ftau // ((a ** 2 - 1) * (b ** 2 - 1)))
    assert G * (a ** 2 - 1) * (b ** 2 - 1) == Ftau
    M3 = a * p * (1 - p ** 2) + u * (u ** 2 - 1)
    F4 = 2 * a * p * u * (p ** 2 - 1) + (u ** 2 - 1) * (u ** 2 - 3 * p ** 2)
    print("G: degree %d in a, total degree %d, %d terms" % (G.degree(a), G.degree(), len(G.monomials())))

    def X(f):
        return -(G.derivative(p) + a * G.derivative(u)) * f.derivative(a) \
            + G.derivative(a) * (f.derivative(p) + a * f.derivative(u))

    assert X(G) == 0 and X(u) - a * X(p) == 0
    forms = {r["name"]: r for r in json.load(open(os.path.join(here, "..", "data", "lowq_forms.json")))}
    Fsig = poly(forms["sigma_4"]["numerator"])(1, a, b, u, -p, 1)
    T = PolynomialRing(QQ, "p,u")
    pp, uu = T.gens()
    # sigma_4 is a combination of omega_4 and z_00*tau:  F_sigma = lam * F4 * corner + mu * G  on the tangent line
    lead = lambda f: f.coefficient({a: 5})                                                      # noqa: E731
    lam = -lead(G).coefficients()[0] / lead(F4 * corner).coefficients()[0]
    rel = [(Fsig - c * (lam * F4 * corner + G)) for c in [Fsig.coefficients()[0] / (lam * F4 * corner + G).coefficients()[0]]]
    print("sigma_4 = c * (%s * omega_4 + z_00 tau) on tangent lines:" % lam, rel[0] == 0, flush=True)
    variants = {
        # sigma_4 / omega_4 = F_sigma / (F4 * prod_corner l): constant on curves of genus 1 with m_O = 0
        "B": [(Fsig, 1), (F4, -1), (corner, -1)],
        # omega_3^4 / omega_4^3 = M3^4 prod_edge l / (F4^3 prod_corner l): constant on curves missing the nodes
        "A": [(M3, 4), (F4, -3), (edge, 1), (corner, -1)],
    }
    which = sys.argv[1] if len(sys.argv) > 1 else "B"
    fs = variants[which]
    H = S(0)
    for i, (fi, ei) in enumerate(fs):
        term = ei * X(fi)
        for k, (fk, _) in enumerate(fs):
            if k != i:
                term *= fk
        H += term
    # the lift of a leaf lies in G = 0, so H may be reduced modulo G as a polynomial in a over Q(p, u)
    print("variant %s: H of degree %d in a, total degree %d, %d terms (%.0f s)"
          % (which, H.degree(a), H.degree(), len(H.monomials()), time.time() - t0), flush=True)
    Rr = T(G.resultant(H, a))
    print("R = Res_a(G, H): total degree %d, %d terms (%.0f s)" % (Rr.degree(), len(Rr.monomials()), time.time() - t0),
          flush=True)
    assert Rr != 0, "the ratio is a first integral of the web of tau: no information"
    fac = factor(Rr)
    print("factorisation of R: %d distinct factors (%.0f s)" % (len(fac), time.time() - t0), flush=True)
    out = []
    for r, e in fac:
        rp, ru = r.derivative(pp), r.derivative(uu)
        if ru == 0:
            leaf = "p = const (dual of a point at infinity)"
        else:
            num = sum(T(G.coefficient({a: k})(0, pp, uu)) * (-rp) ** k * ru ** (G.degree(a) - k)
                      for k in range(G.degree(a) + 1))
            leaf = "LEAF of the web of tau" if num % r == 0 else "not a leaf"
        desc = str(r) if r.degree() <= 6 else "(degree %d, %d terms)" % (r.degree(), len(r.monomials()))
        print("   degree %3d  multiplicity %2d  %-40s %s" % (r.degree(), e, leaf, desc), flush=True)
        out.append({"degree": int(r.degree()), "multiplicity": int(e), "leaf": leaf, "factor": str(r)})
    with open(os.path.join(here, "..", "data", "g1e_resultant_%s.json" % which), "w") as fh:
        json.dump(out, fh, indent=0)
    print("done in %.0f s" % (time.time() - t0))
