"""Shared definitions for the independent check of Carlson, aiXiv:2612.00004.

Coordinates follow this repository: a magic square is m + i*S + j*D, (i, j) in {-1,0,1}^2,

    m+S     m-S-D   m+D
    m-S+D   m       m+S-D
    m-D     m+S+D   m-S

which is Carlson's Lucas form with (E, alpha, beta) = (m, S, D).  The cell forms are
l_c = m + i*S + j*D.  Everything here is exact (sympy over Q or Q(sqrt 3)).
"""
from itertools import product as iproduct

import sympy as sp

m, S, D = sp.symbols("m S D")
X = (m, S, D)
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
CENTRE = (0, 0)


def ell(c, x=X):
    """Cell form l_c(x) = x0 + i x1 + j x2."""
    i, j = c
    return x[0] + i * x[1] + j * x[2]


def cross(x, y):
    return (
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    )


def Nt(x, w):
    """Carlson's numerator N~(x; w), formula (2), with x = (m, S, D)."""
    E, al, be = x
    w0, w1, w2 = w
    return (
        E**2 * w0**4
        - al**2 * w1**4
        - be**2 * w2**4
        - 3 * (al**2 + be**2) * w1**2 * w2**2
        - 4 * al * be * w1 * w2 * (w1**2 + w2**2)
        + 3 * E**2 * w1**2 * w2**2
    )


# Pole exponents of eta_4 along the cell lines: 2 on the centre line m = 0, 1 elsewhere.
POLE = {c: (2 if c == CENTRE else 1) for c in CELLS}


def den(x):
    """Denominator m^2 * prod_{c != centre} l_c of formula (2) (weight 10)."""
    r = sp.Integer(1)
    for c in CELLS:
        r *= ell(c, x) ** POLE[c]
    return r


def grid_lines():
    """The 8 collinear triples {P, M, Q} of the 3x3 index grid, M the middle cell."""
    out = []
    for t in iproduct(CELLS, repeat=3):
        P, M, Q = t
        if P < Q and len({P, M, Q}) == 3 and (P[0] + Q[0], P[1] + Q[1]) == (2 * M[0], 2 * M[1]):
            out.append((P, M, Q))
    return out


def concurrence_point(cells):
    """Common point (as a primitive integer vector) of the cell lines in `cells`, or None."""
    Mx = sp.Matrix([[1, i, j] for (i, j) in cells])
    ns = Mx.nullspace()
    if len(ns) != 1:
        return None
    v = ns[0]
    v = v * sp.lcm([sp.fraction(e)[1] for e in v])
    g = sp.gcd(list(v))
    v = v / g
    # normalise sign: first non-zero entry positive
    for e in v:
        if e != 0:
            if e < 0:
                v = -v
            break
    return tuple(int(e) for e in v)


def pullback(xpar, u, v, du, dv):
    """Pull eta_4 back along a parametrisation x(u, v) (3-vector of expressions).

    Returns (numer, denom) with numer = N~(x; x x dx) a polynomial in du, dv and denom = den(x).
    eta_4 = numer / denom * (homogeneous quartic in du, dv).
    """
    xu = [sp.diff(e, u) for e in xpar]
    xv = [sp.diff(e, v) for e in xpar]
    dx = [xu[k] * du + xv[k] * dv for k in range(3)]
    w = cross(xpar, dx)
    return sp.expand(Nt(xpar, w)), den(xpar)


def coeffs_in(numer, du, dv, mdeg=4):
    """Coefficients c_k of du^(mdeg-k) dv^k, k = 0..mdeg."""
    P = sp.Poly(numer, du, dv)
    return [sp.expand(P.coeff_monomial(du ** (mdeg - k) * dv**k)) for k in range(mdeg + 1)]


def ord_at(expr, t, gens_other):
    """Order in t (t-adic valuation over Q(other generators)) of a rational function."""
    expr = sp.together(expr)
    n, d = sp.fraction(expr)
    return _ordpoly(n, t, gens_other) - _ordpoly(d, t, gens_other)


def _ordpoly(p, t, gens_other):
    p = sp.expand(p)
    if p == 0:
        return sp.oo
    P = sp.Poly(p, t, *gens_other)
    return min(mon[0] for mon in P.monoms())

