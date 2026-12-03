"""Curves of genus 1 through the nodes of one hourglass only (PART3.md, section 1.2).

usage:  sage-python support_resultants.py     (exact; reads ../data/explicit_forms.json, ../data/more_forms.json)

gamma_1: the quartic differential off the nodes in the character T = {(-1,-1), (1,1)} (Part 1, section 6;
Part 2, 4.3).  Its orders along the exceptional curves are 0 over A1, A2, B1, -2 over B2 and -1 over the
four type O points.  On a curve C of genus 1 whose plane image passes through no triple point other than
A1, A2, B1, gamma_1 and omega_4 restrict to constant multiples of dz^4, so

    Phi = gamma_1^2 / omega_4^2 = C4^2 / ( F4^2 * (1 - (a+b)^2) * (1 - (a-b)^2)^2 )

is constant on the lift (C4 = the moving part of the numerator of gamma_1 on a tangent line).  If moreover
m_A + m_B1 < d, tau vanishes on C.  The script computes
  (i)  R1 = Res_a(G, H),  H = X(log Phi) * (denominators), X the contact vector field of the web of tau;
  (ii) R2 = Res_a(G, C4)   (the case gamma_1 = 0 on C),
factors both and tests every non-linear factor for being the dual of a leaf of the web of tau.
"""
import json
import os
import time

from sage.all import QQ, PolynomialRing, factor

here = os.path.dirname(os.path.abspath(__file__))
R6 = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
g6 = R6.gens()
S = PolynomialRing(QQ, "a,p,u")
a, p, u = S.gens()
T = PolynomialRing(QQ, "p,u")
pp, uu = T.gens()
b = a * p - u


def poly(lst):
    return sum(c * g6[0] ** A[0] * g6[1] ** A[1] * g6[2] ** A[2] * g6[3] ** B[0] * g6[4] ** B[1] * g6[5] ** B[2]
               for A, B, c in lst)


def moving(P):
    F = S(P(1, a, b, u, -p, 1))
    for lf in (a - 1, a + 1, b - 1, b + 1):
        while F % lf == 0:
            F //= lf
    return F


def leaf(f, r):
    rp, ru = r.derivative(pp), r.derivative(uu)
    n = f.degree(a)
    return sum(T(f.coefficient({a: k})(0, pp, uu)) * (-rp) ** k * ru ** (n - k) for k in range(n + 1)) % r == 0


def report(name, Rr, tests):
    print("%s: degree %d, %d terms" % (name, Rr.degree(), len(Rr.monomials())), flush=True)
    out = []
    for r, mult in factor(Rr):
        if r.degree() == 1 or r.derivative(uu) == 0:
            kind = "line"
        else:
            kind = ", ".join("%s: %s" % (k, "LEAF" if leaf(f, r) else "no") for k, f in tests.items())
            print("   non-linear factor of degree %d, multiplicity %d, %d terms: %s"
                  % (r.degree(), mult, len(r.monomials()), kind), flush=True)
        out.append({"degree": int(r.degree()), "multiplicity": int(mult), "kind": kind})
    print("   linear factors: %d" % sum(1 for o in out if o["kind"] == "line"))
    return out


if __name__ == "__main__":
    t0 = time.time()
    e = json.load(open(os.path.join(here, "..", "data", "explicit_forms.json")))
    more = json.load(open(os.path.join(here, "..", "data", "more_forms.json")))
    gam = next(r for r in more if r["m"] == 4 and sorted(map(tuple, r["T"])) == [(-1, -1), (1, 1)])
    print("gamma_1 orders:", gam["orders"])
    G = moving(poly(e["tau_P9"]))
    C4 = moving(poly(gam["numerator"]))
    F4 = 2 * a * p * u * (p ** 2 - 1) + (u ** 2 - 1) * (u ** 2 - 3 * p ** 2)
    print("G: degree %d in a; C4: degree %d in a, total degree %d" % (G.degree(a), C4.degree(a), C4.degree()))

    def X(f):
        return -(G.derivative(p) + a * G.derivative(u)) * f.derivative(a) \
            + G.derivative(a) * (f.derivative(p) + a * f.derivative(u))

    fs = [(C4, 2), (F4, -2), (1 - (a + b) ** 2, -1), (1 - (a - b) ** 2, -2)]
    H = S(0)
    for i, (fi, ei) in enumerate(fs):
        term = ei * X(fi)
        for k, (fk, _) in enumerate(fs):
            if k != i:
                term *= fk
        H += term
    res = {}
    R1 = T(G.resultant(H, a))
    assert R1 != 0
    res["R1"] = report("R1 = Res_a(G, H)", R1, {"tau": G})
    R2 = T(G.resultant(C4, a))
    assert R2 != 0
    res["R2"] = report("R2 = Res_a(G, C4)", R2, {"tau": G, "gamma_1": C4})
    json.dump(res, open(os.path.join(here, "..", "data", "support_resultants.json"), "w"), indent=0)
    print("done in %.0f s" % (time.time() - t0))
