"""Explicit low-degree symmetric differentials, exactly over Q.

usage:  sage-python explicit_forms.py

1. Recovers Carlson's omega_4: the space (m, n, T) = (4, 0, {}) regular on the resolution is
   one-dimensional and spanned by  Ntilde * prod_{c != centre} l_c  (his formula (4.2)).
2. Extracts the twisted quartic  tau  in the character T = {centre}, twist -h:
        tau = z_00 * P9(x; w) / prod_c l_c^2 ,   a section of S^4 Omega(-h) off the nodes,
   prints P9, its orders along the exceptional curves over each triple point, and the
   restriction  F_tau(a, p, u) = P9(1, a, a p - u; u, -p, 1)  to the tangent line b = p a - u.
3. Extracts omega_3 (character = the four cells (+-1,0),(0,+-1)).

Everything is written to ../data/explicit_forms.json (numerators as lists of
[x-exponents, w-exponents, coefficient], standard monomials: no monomial divisible by x0*w0).
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, PolynomialRing, factor, gcd  # noqa: E402
from symdiff import (CELLS, GRID_LINES, PRIMES, cross, exact_kernel, modular_kernel,  # noqa: E402
                     pole_orders, triple_point)

R = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
x0, x1, x2, w0, w1, w2 = R.gens()
X, W = (x0, x1, x2), (w0, w1, w2)


def to_poly(d):
    return sum(c * X[0] ** A[0] * X[1] ** A[1] * X[2] ** A[2] * W[0] ** B[0] * W[1] ** B[1] * W[2] ** B[2]
               for (A, B), c in d.items())


def standard(f):
    """Reduce modulo x.w to standard monomials (no monomial divisible by x0*w0)."""
    f = R(f)
    while True:
        bad = [(mon, c) for mon, c in zip(f.monomials(), f.coefficients()) if mon.degree(x0) and mon.degree(w0)]
        if not bad:
            return f
        for mon, c in bad:
            f = f - c * mon + c * (mon // (x0 * w0)) * (-(x1 * w1 + x2 * w2))


def ell(c):
    return x0 + c[0] * x1 + c[1] * x2


def poly_dump(f):
    return sorted([[int(e) for e in mon.degrees()[:3]], [int(e) for e in mon.degrees()[3:]], int(c)]
                  for mon, c in zip(f.monomials(), f.coefficients()))


def dump(d):
    return [[list(A), list(B), c] for (A, B), c in sorted(d.items())]


def node_orders(m, n, T, p=PRIMES[0]):
    """For each triple point: the largest k such that every section off the nodes in this
    character has order >= k along the exceptional curves over it (negative = pole); computed
    modulo p from the dimension drop when the condition 'order >= k' is imposed there alone.
    Meaningful when the space is one-dimensional."""
    res = {}
    base = modular_kernel(m, n, T, p)[1].shape[1]
    for g in GRID_LINES:
        k = -(m // 2)
        while k < 4 and modular_kernel(m, n, T, p, mu_by_line={g: k + 1})[1].shape[1] == base:
            k += 1
        res[str(triple_point(g))] = k
    return res


def verify_form(P, m, n, T, mu_by_line=None):
    """Independent symbolic check (Sage polynomials, no sampling) that the numerator P satisfies
    condition (L) on all nine cell lines and, if given, condition (N) with the orders mu_by_line."""
    S = PolynomialRing(QQ, "s,f,t")
    s, f, t = S.gens()
    e = pole_orders(m, T)
    for c in CELLS:
        P0, P1, vf = (-c[0], 1, 0), (-c[1], 0, 1), (1, 0, 0)
        xx = [P0[i] + s * P1[i] + f * vf[i] for i in range(3)]
        X0 = [P0[i] + s * P1[i] for i in range(3)]
        W0, W1, W2 = cross(P0, P1), cross(X0, vf), cross(vf, P1)
        ww = [W0[i] + t * W1[i] + f * W2[i] for i in range(3)]
        loc = P(*(xx + ww))
        eps = 1 if c in T else 0
        for k in range(m + 1):
            need = e[c] - (k + eps) // 2
            ck = loc.coefficient({t: k})
            if need > 0 and ck != 0:
                assert min(mon.degree(f) for mon in ck.monomials()) >= need, ("line", c, k)
    for g, mu in (mu_by_line or {}).items():
        kmax = 2 * sum(e[c] for c in g) - m - sum(1 for c in g if c in T) + mu
        X0 = triple_point(g)
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        k0 = next(k for k in range(3) if X0[k] != 0)
        vA, vB = [basis[k] for k in range(3) if k != k0]
        d = [vA[i] + s * vB[i] for i in range(3)]
        xx = [X0[i] + f * d[i] for i in range(3)]            # f plays the role of u
        W0, W1, W2 = cross(X0, d), cross(X0, vB), cross(d, vB)
        ww = [W0[i] + t * (W1[i] + f * W2[i]) for i in range(3)]   # t plays the role of epsilon
        loc = P(*(xx + ww))
        for mon, coef in zip(loc.monomials(), loc.coefficients()):
            D, l = mon.degree(f), mon.degree(t)
            assert not (l < kmax - 2 * D), ("node", g, D, l)
    return True


if __name__ == "__main__":
    out = {}
    # 1. omega_4
    pr, ker = exact_kernel(4, 0, (), mu=0)
    assert len(ker) == 1, len(ker)
    N4 = (x0 ** 2 * w0 ** 4 - x1 ** 2 * w1 ** 4 - x2 ** 2 * w2 ** 4 - 3 * (x1 ** 2 + x2 ** 2) * w1 ** 2 * w2 ** 2
          - 4 * x1 * x2 * w1 * w2 * (w1 ** 2 + w2 ** 2) + 3 * x0 ** 2 * w1 ** 2 * w2 ** 2)
    carlson = standard(N4 * R.prod(ell(c) for c in CELLS if c != (0, 0)))
    mine = to_poly(ker[0])
    ratio = mine.coefficients()[0] / carlson.monomial_coefficient(mine.monomials()[0])
    assert mine == ratio * carlson
    print("1. omega_4 recovered: regular space of (m,n,T)=(4,0,{}) is spanned by Carlson's form; scalar", ratio)
    assert verify_form(carlson, 4, 0, (), {g: 0 for g in GRID_LINES})
    print("   symbolic check: Carlson's numerator satisfies (L) on 9 lines and (N) with mu = 0 at 8 triple points")
    try:
        verify_form(carlson, 4, 0, (), {GRID_LINES[0]: 1})
        raise SystemExit("negative control failed")
    except AssertionError:
        print("   negative control: it does not vanish along the exceptional curves (mu = 1 fails), as expected")
    _, orb4 = exact_kernel(4, 0, ())
    print("   sections off the nodes, trivial character, m=4: dimension", len(orb4), "(over Q)")
    out["H4_trivial"] = [dump(d) for d in orb4]

    # 2. the twisted quartic tau
    T = ((0, 0),)
    pr, ker = exact_kernel(4, -1, T)
    assert len(ker) == 1 and pr.a == 9
    P9 = to_poly(ker[0])
    P9 = P9 / gcd(P9.coefficients())
    print("\n2. twisted quartic tau = z_00 * P9(x;w) / prod l_c^2, a section of S^4 Omega(-h) off the nodes")
    print("   P9 has", len(P9.monomials()), "standard monomials; factorisation:", factor(P9))
    out["tau_P9"] = poly_dump(P9)
    assert verify_form(P9, 4, -1, T)
    print("   symbolic check: P9 satisfies (L) on all nine cell lines")
    print("   order along the exceptional curves over each triple point (negative = pole):")
    orders = node_orders(4, -1, T)
    assert verify_form(P9, 4, -1, T, {g: orders[str(triple_point(g))] for g in GRID_LINES})
    for k, v in orders.items():
        print("     ", k, ":", v)
    out["tau_node_orders"] = orders
    S = PolynomialRing(QQ, "a,p,u")
    a, p, u = S.gens()
    Ftau = P9(1, a, a * p - u, u, -p, 1)
    print("   F_tau(a,p,u) = P9(1, a, ap-u; u, -p, 1) =", factor(Ftau))
    print("   degree in a:", Ftau.degree(a))
    out["F_tau"] = str(Ftau)
    F4 = N4(1, a, a * p - u, u, -p, 1)
    print("   (for comparison F_omega4 =", factor(F4), ")")

    # 3. omega_3
    T3 = ((-1, 0), (0, -1), (0, 1), (1, 0))
    pr3, ker3 = exact_kernel(3, 0, T3)
    assert len(ker3) == 1
    P3 = to_poly(ker3[0])
    P3 = P3 / gcd(P3.coefficients())
    print("\n3. omega_3 = z_T * P(x;w)/prod l^e (T = the four cells (+-1,0),(0,+-1)); numerator degree", pr3.a)
    print("   P =", factor(P3))
    o3 = node_orders(3, 0, T3)
    assert verify_form(P3, 3, 0, T3, {g: o3[str(triple_point(g))] for g in GRID_LINES})
    print("   orders along exceptional curves (verified symbolically):", o3)
    out["omega3_P"] = poly_dump(P3)
    out["omega3_node_orders"] = o3
    # reduced numerator of tau: P9 = l_(1,0) l_(-1,0) l_(0,1) l_(0,-1) * P5 modulo x.w
    edge = R.prod(ell(c) for c in [(1, 0), (-1, 0), (0, 1), (0, -1)])
    Rq = R.quotient(R.ideal(x0 * w0 + x1 * w1 + x2 * w2))
    P5 = R.ideal(x0 * w0 + x1 * w1 + x2 * w2, edge).reduce(P9)   # zero iff edge | P9 modulo x.w
    print("\n4. P9 modulo (x.w, l_(1,0) l_(-1,0) l_(0,1) l_(0,-1)) =", P5,
          " (zero means: tau = z_00 * P5 / (x0^2 * prod_edge l * prod_corner l^2))")

    # 5. lines that are integral curves of the webs of tau and omega_3 (affine lines b = p*a - u)
    print("\n5. lines b = p a - u (chart x0 = 1, a = x1, b = x2) that are integral curves:")
    Spu = PolynomialRing(QQ, "p,u")
    F3 = P3(1, a, a * p - u, u, -p, 1)
    for name, Fw in (("tau", Ftau), ("omega_3", F3), ("omega_4", F4)):
        cell = (a ** 2 - 1) * ((a * p - u) ** 2 - 1)
        G = Fw
        while G % (a - 1) == 0:
            G //= (a - 1)
        while G % (a + 1) == 0:
            G //= (a + 1)
        for lf in (a * p - u - 1, a * p - u + 1):
            while G % lf == 0:
                G //= lf
        coeffs = [Spu(G.coefficient({a: k}).subs({a: 0})) for k in range(G.degree(a) + 1)]
        Iline = Spu.ideal(coeffs)
        comps = Iline.radical().primary_decomposition() if Iline.dimension() >= 0 else []
        print("   %-8s moving part of degree %d in a; lines:" % (name, G.degree(a)),
              [c.gens() for c in comps] if comps else "none")
        out["lines_" + name] = [str(c.gens()) for c in comps]
    # the two conics of Carlson's web: 4(a^2 -+ a b + b^2) = 3
    Sab = PolynomialRing(QQ, "A,B")
    A_, B_ = Sab.gens()
    for sgn in (1, -1):
        con = 4 * (A_ ** 2 - sgn * A_ * B_ + B_ ** 2) - 3
        # tangent direction (da, db) = (con_B, -con_A); w = (a db - b da, -db, da)
        da_, db_ = con.derivative(B_), -con.derivative(A_)
        wv = (A_ * db_ - B_ * da_, -db_, da_)
        for name, Pn in (("tau", P9), ("omega_3", P3), ("omega_4", N4)):
            val = Pn(1, A_, B_, *wv) % con
            print("   conic 4(a^2 %s ab + b^2) = 3 is %s integral curve of the web of %s"
                  % ("-" if sgn == 1 else "+", "an" if val == 0 else "NOT an", name))

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "explicit_forms.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=0)
    print("\nwritten", os.path.normpath(path))
