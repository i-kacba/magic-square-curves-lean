"""The 3-web of omega_3 has a rational first integral; all its leaves are rational.

usage:  sage-python omega3_web.py        (exact, a few seconds; reads ../data/explicit_forms.json)

Chart x0 = 1, a = x1, b = x2; tangent line b = p*a - u, i.e. (c0 : c1 : c2) = (u : -p : 1) in
the dual plane.  Checked here:

 1. P(1, a, a p - u; u, -p, 1) = (a^2 - 1)(b^2 - 1) * M3,   M3 = a p (1 - p^2) + u (u^2 - 1),
    where P is the numerator of omega_3 (so the web is linear in the point of tangency a);
 2. kappa3 = p^2 (u^2 - 1) / (u^2 (p^2 - 1))  satisfies
        d kappa3/dp + a * d kappa3/du = -2 p M3 / (u^3 (p^2 - 1)^2),
    so kappa3 is constant along every integral curve that is not a line;
 3. the level set kappa3 = lam is the quartic  Q_lam : (1-lam) c0^2 c1^2 - c1^2 c2^2 + lam c0^2 c2^2 = 0
    of the dual plane, the image of the conic (1-lam) Y2^2 - Y0^2 + lam Y1^2 = 0 under
    Y_i = 1/c_i; it has nodes at the three coordinate points and passes through the nine grid
    points only at (1:0:0) and (1:+-1:+-1) for lam not in {0, 1, infinity};
 4. the same for omega_4 (Carlson's first integral), as a control of the conventions.
"""
import json
import os
import sys

from sage.all import QQ, PolynomialRing, FractionField, factor

here = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(here, "..", "data", "explicit_forms.json")))
R = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
x0, x1, x2, w0, w1, w2 = R.gens()


def poly(lst):
    return sum(c * x0 ** A[0] * x1 ** A[1] * x2 ** A[2] * w0 ** B[0] * w1 ** B[1] * w2 ** B[2] for A, B, c in lst)


if __name__ == "__main__":
    P3 = poly(data["omega3_P"])
    S = PolynomialRing(QQ, "a,p,u")
    a, p, u = S.gens()
    K = FractionField(S)
    F3 = P3(1, a, a * p - u, u, -p, 1)
    b = a * p - u
    M3 = a * p * (1 - p ** 2) + u * (u ** 2 - 1)
    ratio = K(F3) / ((a ** 2 - 1) * (b ** 2 - 1) * M3)
    assert ratio in QQ and ratio != 0, ratio
    print("1. F3 = (%s) * (a^2-1)(b^2-1) * [a p (1-p^2) + u (u^2-1)]" % ratio)
    k3 = K(p ** 2 * (u ** 2 - 1)) / (u ** 2 * (p ** 2 - 1))
    lhs = k3.derivative(p) + a * k3.derivative(u)
    assert lhs == K(-2 * p * M3) / (u ** 3 * (p ** 2 - 1) ** 2)
    print("2. d(kappa3)/dp + a d(kappa3)/du = -2 p M3 / (u^3 (p^2-1)^2): kappa3 is a first integral")
    T = PolynomialRing(QQ, "c0,c1,c2,lam")
    c0, c1, c2, lam = T.gens()
    Q = (1 - lam) * c0 ** 2 * c1 ** 2 - c1 ** 2 * c2 ** 2 + lam * c0 ** 2 * c2 ** 2
    # kappa3 = lam  <=>  Q = 0 with (c0:c1:c2) = (u:-p:1)
    Su = PolynomialRing(QQ, "p,u,lam")
    pp, uu, ll = Su.gens()
    assert Q(uu, -pp, 1, ll) == pp ** 2 * (uu ** 2 - 1) - ll * uu ** 2 * (pp ** 2 - 1)
    grads = [Q.derivative(v) for v in (c0, c1, c2)]
    for pt in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        assert Q(*pt, lam) == 0 and all(g(*pt, lam) == 0 for g in grads)
    on = {}
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            on[(i, j)] = factor(Q(1, i, j, lam)) if Q(1, i, j, lam) != 0 else 0
    print("3. Q_lam at the grid points (1:i:j) (0 = on every member):", on)
    assert all(on[c] == 0 for c in [(0, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)])
    print("   Q_lam is a quartic with three nodes (coordinate points): its components are rational,")
    print("   so every non-linear integral curve of the web of omega_3 is a rational curve (dual of Q_lam, class 6).")
    # 4. control: Carlson's first integral for omega_4
    N4 = (x0 ** 2 * w0 ** 4 - x1 ** 2 * w1 ** 4 - x2 ** 2 * w2 ** 4 - 3 * (x1 ** 2 + x2 ** 2) * w1 ** 2 * w2 ** 2
          - 4 * x1 * x2 * w1 * w2 * (w1 ** 2 + w2 ** 2) + 3 * x0 ** 2 * w1 ** 2 * w2 ** 2)
    F4 = N4(1, a, a * p - u, u, -p, 1)
    assert F4 == 2 * a * p * u * (p ** 2 - 1) + (u ** 2 - 1) * (u ** 2 - 3 * p ** 2)
    k4 = K(p * (p ** 2 - u ** 2)) / (u ** 2 - 1)
    assert k4.derivative(p) + a * k4.derivative(u) == K(-F4) / (u ** 2 - 1) ** 2
    print("4. control: Carlson's identities for omega_4 hold in the same conventions")
