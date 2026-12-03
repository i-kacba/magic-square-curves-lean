"""Hensel-lift a mod-p solution of the S3 sextic system and try to recognise it over Q
(PART2.md section 6).  Configuration 7d, basis cells (0,1), (1,0), (1,1):
  x^2 = m + D, y^2 = m + S, z^2 = m + S + D,
other cells:  (0,0): x^2 + y^2 - z^2,  (-1,0): 2x^2 + y^2 - 2z^2,  (0,-1): x^2 + 2y^2 - 2z^2,
              (1,-1): 2y^2 - z^2 (a pair of lines through (1:0:0)).
Unknowns: the cubic F (coefficient of x^2 y normalised to 1) and binary cubics G1, G2, G3 with
F o phi_i = G_i^2 on the three smooth conics; plus the line-pair conditions F(1,0,0) = 0 and
disc(F|line / u) = 0 in Q(sqrt 2).  24 equations, 21 unknowns; p-adic Newton from a mod-p point,
then rational reconstruction of F.

Run: .venv/bin/python -I search/low-degree/sextic_lift.py [p] [F mod p as 10 integers]
"""
import json
import os
import sys
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lowdeg import conic_param  # noqa: E402

x, y, z, s, t, u, v, w = sp.symbols('x y z s t u v w')
MONO3 = [(a, b, 3 - a - b) for a in range(3, -1, -1) for b in range(3 - a, -1, -1)]
NORM = 1   # index of the coefficient fixed to 1 (x^2 y)


KAPPA = [1, 1, 1]   # constants kappa_i with F o phi_i = kappa_i G_i^2 (set in main from the mod-p data)


def system():
    Fc = sp.symbols('f0:10')
    F = sum(c * x**e[0] * y**e[1] * z**e[2] for c, e in zip(Fc, MONO3))
    conics = [x**2 + y**2 - z**2, 2*x**2 + y**2 - 2*z**2, x**2 + 2*y**2 - 2*z**2]
    points = [(0, 1, 1), (1, 0, 1), (0, 1, 1)]
    Gs = [sp.symbols('g%d_0:4' % i) for i in range(3)]
    eqs = []
    params = []
    for Q, P, G in zip(conics, points, Gs):
        M = sp.hessian(Q, (x, y, z)) / 2
        X = conic_param(M, P, (s, t))
        params.append(X)
        f = sp.Poly(sp.expand(F.subs({x: X[0], y: X[1], z: X[2]}, simultaneous=True)), s, t)
        g = G[0] * s**3 + G[1] * s**2 * t + G[2] * s * t**2 + G[3] * t**3
        diff = sp.Poly(sp.expand(f.as_expr() - KAPPA[len(params) - 1] * g**2), s, t)
        eqs += [diff.coeff_monomial(s**k * t**(6 - k)) for k in range(7)]
    # line pair 2 y^2 = z^2 through (1:0:0): y = w u, z = u, x = v with w^2 = 1/2
    f = sp.Poly(sp.expand(F.subs({x: v, y: w * u, z: u}, simultaneous=True)), u, v)
    c = [sp.rem(sp.expand(f.coeff_monomial(u**k * v**(3 - k))), w**2 - sp.Rational(1, 2), w) for k in range(4)]
    eqs.append(c[0])
    disc = sp.Poly(sp.rem(sp.expand(c[2]**2 - 4 * c[1] * c[3]), w**2 - sp.Rational(1, 2), w), w)
    eqs.append(disc.coeff_monomial(1))
    eqs.append(disc.coeff_monomial(w))
    unknowns = [Fc[i] for i in range(10) if i != NORM] + [g for G in Gs for g in G]
    eqs = [sp.expand(e.subs(Fc[NORM], 1)) for e in eqs]
    # integral coefficients, so that values at integer points are integers
    scaled = []
    for e in eqs:
        if e == 0:
            continue
        den = sp.ilcm(1, 1, *[sp.Rational(c).q for c in sp.Poly(e, *unknowns).coeffs()])
        scaled.append(sp.expand(e * den))
    return scaled, unknowns, Fc, Gs, params


def modinv(a, m):
    return pow(a % m, -1, m)


def solve_mod_p(J, rhs, p):
    """Least-squares-free solve: pick independent rows; J is a list of rows (ints mod p)."""
    n = len(J[0])
    rows = [list(r) + [b] for r, b in zip(J, rhs)]
    piv_cols, r = [], 0
    for col in range(n):
        pr = next((i for i in range(r, len(rows)) if rows[i][col] % p), None)
        if pr is None:
            return None
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = modinv(rows[r][col], p)
        rows[r] = [a * inv % p for a in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] % p:
                f = rows[i][col]
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[r])]
        piv_cols.append(col)
        r += 1
    # consistency of the remaining rows
    for i in range(r, len(rows)):
        if rows[i][n] % p:
            return 'inconsistent'
    return [rows[i][n] for i in range(n)]


def rational_reconstruct(a, m):
    """Find p/q with |p|, q <= sqrt(m/2) and p = a q mod m."""
    import math
    bound = math.isqrt(m // 2)
    r0, r1 = m, a % m
    s0, s1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1, s1)


def main():
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    # default: the non-sign-invariant mod-7 solution for basis (0,1), (1,0), (1,1) of 7d
    F0 = [int(a) for a in sys.argv[2:12]] if len(sys.argv) > 11 else [0, 1, 6, 0, 2, 4, 6, 3, 1, 3]
    sqrt_tab = {a * a % p: a for a in range(p)}
    nonres = next(a for a in range(2, p) if a not in sqrt_tab)
    # constants: restrict F0 to the three conics (with the same rational parametrisations) mod p
    _, _, Fc0, _, params0 = system()
    for k, X in enumerate(params0):
        Fx = sum(F0[i] * X[0]**e[0] * X[1]**e[1] * X[2]**e[2] for i, e in enumerate(MONO3))
        f = sp.Poly(sp.expand(Fx), s, t)
        lead = next(int(f.coeff_monomial(s**(6 - j) * t**j)) % p for j in range(7)
                    if int(f.coeff_monomial(s**(6 - j) * t**j)) % p)
        KAPPA[k] = 1 if lead in sqrt_tab else nonres
    print('constants kappa_i:', KAPPA, flush=True)
    eqs, unknowns, Fc, Gs, params = system()
    inv = modinv(F0[NORM], p)
    F0 = [a * inv % p for a in F0]
    # G_i mod p: square roots of F o phi_i
    vals = {Fc[i]: F0[i] for i in range(10)}
    sol = {k: vals[k] for k in vals if k != Fc[NORM]}
    for k, (X, G) in enumerate(zip(params, Gs)):
        Fx = sum(F0[i] * X[0]**e[0] * X[1]**e[1] * X[2]**e[2] for i, e in enumerate(MONO3))
        f = sp.Poly(sp.expand(Fx), s, t)
        coeffs = [int(f.coeff_monomial(s**(6 - j) * t**j)) * modinv(KAPPA[k], p) % p for j in range(7)]
        lead = coeffs[0]
        assert lead in sqrt_tab and lead, ('leading coefficient not a non-zero square', coeffs)
        g = [sqrt_tab[lead]]
        inv2 = modinv(2 * g[0], p)
        for k in range(1, 4):
            acc = coeffs[k] - sum(g[i] * g[k - i] for i in range(1, k))
            g.append(acc * inv2 % p)
        for k, gk in enumerate(g):
            sol[G[k]] = gk
    # check the starting point
    f_val = [int(sp.Rational(e.subs(sol))) for e in eqs]
    assert all(fv % p == 0 for fv in f_val), f_val
    Jsym = sp.Matrix(eqs).jacobian(unknowns)
    Jlam = sp.lambdify(unknowns, Jsym.tolist(), 'math')
    flam = sp.lambdify(unknowns, eqs, 'math')
    # p-adic Newton (linear Hensel, one digit at a time) with exact integers
    mod = p
    cur = [sol[k] for k in unknowns]
    J0 = [[int(sp.Rational(a)) % p for a in row] for row in Jlam(*[sp.Integer(c) for c in cur])]
    rank_ok = solve_mod_p(J0, [0] * len(J0), p)
    print('Jacobian mod p full column rank:', rank_ok not in (None,), flush=True)
    if rank_ok is None:
        print('singular Jacobian: the mod-p point is not a reduced isolated solution; stop')
        return
    for step in range(80):
        fv = [int(sp.Rational(a)) for a in flam(*[sp.Integer(c) for c in cur])]
        if all(a % (mod * p) == 0 for a in fv):
            mod *= p
            continue
        rhs = [(-(a // mod)) % p for a in fv]
        J = [[int(sp.Rational(a)) % p for a in row] for row in Jlam(*[sp.Integer(c) for c in cur])]
        delta = solve_mod_p(J, rhs, p)
        if delta in (None, 'inconsistent'):
            print('Hensel step failed at precision p^%d: %s' % (step, delta))
            return
        cur = [(c + d * mod) for c, d in zip(cur, delta)]
        mod *= p
    Fp = {unknowns[i]: cur[i] for i in range(9)}
    recon = []
    for i in range(10):
        if i == NORM:
            recon.append(Fraction(1))
            continue
        recon.append(rational_reconstruct(Fp[Fc[i]] % mod, mod))
    print('precision p^%d' % (len(str(mod))), 'reconstructed F coefficients:', [str(r) for r in recon])
    if all(r is not None for r in recon):
        exact = {Fc[i]: sp.Rational(recon[i].numerator, recon[i].denominator) for i in range(10)}
        F = sum(exact[Fc[i]] * x**e[0] * y**e[1] * z**e[2] for i, e in enumerate(MONO3))
        print('candidate cubic over Q:', sp.factor(F))
        json.dump({'p': p, 'F': [str(r) for r in recon], 'cubic': str(F)},
                  open(os.path.join(HERE, 'sextic_lift_result.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
