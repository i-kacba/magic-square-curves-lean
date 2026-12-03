"""Exact forms for weight patterns found by lowq.py, with a symbolic verification (PART2.md, section 2).

usage:  sage-python lowq_forms.py          (writes ../data/lowq_forms.json)

For each listed (q, m, weights (centre, edge cells, corner cells), orders along E) the numerator
P(x; w) of bidegree (q, m) is reconstructed over Q from five primes and then checked
symbolically (Sage polynomials, no sampling):
  (L)  the coefficient of df^k ds^(m-k) vanishes along L_c to order >= ceil((a_c - k)/2);
  (N)  at the triple point of the grid line g, with a_g the sum of the three weights: the part of
       degree D of the local numerator is divisible by (A dB - B dA)^(a_g - m - 2D + mu_g).
The form is  omega = P(x; x cross dx) * prod_c z_c^(-a_c),  a section of S^m Omega(n h) with
n = 2q + 4m - sum a_c and order >= mu_g along the exceptional curves over the triple points.
"""
import json
import os
import sys
from fractions import Fraction
from math import gcd

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, PolynomialRing, factor  # noqa: E402
from symdiff import CELLS, GRID_LINES, PRIMES, cross, ratrec, triple_point  # noqa: E402
from lowq import GROUPS, TYPE, LowQ  # noqa: E402

R = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
X = R.gens()

# name, q, m, D4 weights (centre, edges, corners), orders along E by type (A, B, O)
FORMS = [
    ("omega_3", 1, 3, (2, 1, 2), {"A": 1, "B": -1, "O": 0}),
    ("omega_4", 1, 4, (2, 2, 2), {"A": 0, "B": 0, "O": 0}),
    ("sigma_4", 4, 4, (0, 2, 4), {"A": 0, "B": 0, "O": -2}),
    ("rho_6", 4, 6, (4, 3, 4), {"A": 0, "B": -2, "O": -1}),
]


def pattern_of(weights):
    return {c: weights[k] for k, orb in enumerate(GROUPS["d4"]) for c in orb}


def reconstruct(q, m, weights, nprimes=5):
    vecs, modulus, acc, keys = [], 1, None, None
    for p in PRIMES[:nprimes]:
        L = LowQ(q, m, p=p)
        W = np.eye(L.N0)
        for k, orb in enumerate(GROUPS["d4"]):
            W = L.restrict_orbit(W, orb, weights[k])
        assert W.shape[1] == 1, (q, m, weights, W.shape)
        v = np.rint(W[:, 0]).astype(np.int64) % p
        piv = int(np.flatnonzero(v)[0])
        v = (v * pow(int(v[piv]), -1, p)) % p
        if acc is None:
            acc = [0] * L.N0
            keys = [(L.pr.xs[L.pr.ia[j]], L.pr.ws[L.pr.ib[j]]) for j in range(L.N0)]
        inv = pow(modulus, -1, p)
        for j in range(L.N0):
            acc[j] += modulus * (((int(v[j]) - acc[j]) * inv) % p)
        modulus *= p
    vec = [ratrec(a, modulus) for a in acc]
    assert all(x is not None for x in vec)
    den = 1
    for x in vec:
        den = den * x.denominator // gcd(den, x.denominator)
    ints = [int(x * den) for x in vec]
    g = 0
    for x in ints:
        g = gcd(g, x)
    return sum((c // g) * X[0] ** A[0] * X[1] ** A[1] * X[2] ** A[2] * X[3] ** B[0] * X[4] ** B[1] * X[5] ** B[2]
               for (A, B), c in zip(keys, ints) if c)


def verify(P, m, pattern, mu):
    S = PolynomialRing(QQ, "s,f,t")
    s, f, t = S.gens()
    for c in CELLS:
        P0, P1, vf = (-c[0], 1, 0), (-c[1], 0, 1), (1, 0, 0)
        xx = [P0[i] + s * P1[i] + f * vf[i] for i in range(3)]
        X0 = [P0[i] + s * P1[i] for i in range(3)]
        W0, W1, W2 = cross(P0, P1), cross(X0, vf), cross(vf, P1)
        ww = [W0[i] + t * W1[i] + f * W2[i] for i in range(3)]
        loc = P(*(xx + ww))
        for mon in loc.monomials():
            k, i = mon.degree(t), mon.degree(f)
            assert 2 * i >= pattern[c] - k, ("line", c, k, i)
    for g in GRID_LINES:
        kmax = sum(pattern[c] for c in g) - m + mu[TYPE[triple_point(g)][0]]
        X0 = triple_point(g)
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        k0 = next(k for k in range(3) if X0[k] != 0)
        vA, vB = [basis[k] for k in range(3) if k != k0]
        d = [vA[i] + s * vB[i] for i in range(3)]
        xx = [X0[i] + f * d[i] for i in range(3)]
        W0, W1, W2 = cross(X0, d), cross(X0, vB), cross(d, vB)
        ww = [W0[i] + t * (W1[i] + f * W2[i]) for i in range(3)]
        loc = P(*(xx + ww))
        for mon in loc.monomials():
            assert not (mon.degree(t) < kmax - 2 * mon.degree(f)), ("node", g, mon)
    return True


if __name__ == "__main__":
    S3 = PolynomialRing(QQ, "a,p,u")
    a, p, u = S3.gens()
    out = []
    for name, q, m, weights, mu in FORMS:
        P = reconstruct(q, m, weights)
        pattern = pattern_of(weights)
        assert verify(P, m, pattern, mu)
        try:                                               # negative control: one order higher at type O fails
            verify(P, m, pattern, dict(mu, O=mu["O"] + 1))
            sharp = "NOT sharp at O"
        except AssertionError:
            sharp = "sharp at O"
        F = P(1, a, a * p - u, u, -p, 1)
        twist = 2 * q + 4 * m - sum(pattern.values())
        print("%-8s q=%d m=%d weights %s twist %d orders %s: verified (L), (N); %s; %d monomials"
              % (name, q, m, weights, twist, mu, sharp, len(P.monomials())))
        fac = factor(F)
        print("         on the tangent line b = p a - u:", str(fac)[:900])
        out.append({"name": name, "q": q, "m": m, "weights": list(weights), "twist": twist, "E_orders": mu,
                    "numerator": sorted([[int(e) for e in mon.degrees()[:3]], [int(e) for e in mon.degrees()[3:]], int(c)]
                                        for mon, c in zip(P.monomials(), P.coefficients())),
                    "tangent_line": str(fac)})
        sys.stdout.flush()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "lowq_forms.json"), "w") as fh:
        json.dump(out, fh, indent=0)
