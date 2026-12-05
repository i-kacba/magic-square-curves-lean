"""Points of V over F_p and evaluation of (twisted) symmetric tensors there.

psi = sum_T z^T P_T(x; w) / prod_c l_c^(e_c) is evaluated at a point y = (x, z) of V with x = (1, a, b) and
z_c a chosen square root of l_c(x); the result is the binary form (coefficients of da^(m-k) db^k) of each basis
element.  A component is given by terms (mask of T, Problem, kernel of the character (N0 x d), C (d x dim)).
"""
import numpy as np

from symdiff import CELLS, pole_orders
from binforms import binform_table
from modlin import matmul_mod

p = 524287


def sqrt_mod(v):
    v %= p
    r = pow(v, (p + 1) // 4, p)          # p = 3 mod 4
    return r if r * r % p == v else None


def cells_of(msk):
    return tuple(c for k, c in enumerate(CELLS) if msk >> k & 1)


def random_point(rng):
    """A point of V(F_p): all nine l_c(1, a, b) non-zero squares, random signs of the roots."""
    while True:
        a, b = (int(v) for v in rng.integers(2, p - 1, size=2))
        lv = {c: (1 + c[0] * a + c[1] * b) % p for c in CELLS}
        roots = {c: sqrt_mod(lv[c]) for c in CELLS}
        if all(lv[c] and roots[c] is not None for c in CELLS):
            z = {c: roots[c] * int(rng.choice([1, p - 1])) % p for c in CELLS}
            return a, b, lv, z


def eval_component(terms, dim, m, a, b, lv, z):
    """Binary forms (dim x (m+1)) of the basis of one component at the point y = (x, z) of V."""
    out = np.zeros((dim, m + 1), dtype=np.int64)
    tables = {}
    for msk, pr, Kc, C in terms:
        if pr.a not in tables:
            tables[pr.a] = binform_table(pr, a, b, p).astype(np.float64)
        F = np.rint(matmul_mod(np.asarray(Kc, dtype=np.float64).T, tables[pr.a], p)).astype(np.int64)
        e = pole_orders(m, pr.T)
        den = 1
        zT = 1
        for c in CELLS:
            den = den * pow(lv[c], e[c], p) % p
        for c in cells_of(msk):
            zT = zT * z[c] % p
        fac = zT * pow(den, -1, p) % p
        G = np.rint(matmul_mod(C.T.astype(np.float64), F.astype(np.float64), p)).astype(np.int64)
        out = (out + G * fac) % p
    return out
