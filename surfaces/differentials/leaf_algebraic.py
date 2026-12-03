"""Are the leaves of the four 7a foliations algebraic?  (Exploration, floating point; labelled as such.)

A leaf of db = p(a, b, s1, s2) da is integrated with mpmath (Taylor series) together with the branches z_c = sqrt(l_c)
of the six non-central square cells (chart m = 1).  Along the leaf we look for a polynomial relation
P(a, b) = 0 of total degree <= d: the numerical nullity of the matrix of monomials a^i b^j at many leaf points.
A clear gap in the singular values at some d (on two different leaves) says that the leaves are algebraic curves of
plane degree d, i.e. the foliation has a rational first integral; no gap up to d = 12 is evidence against.
Usage: python3 -B leaf_algebraic.py [root] [a0] [b0] [dmax]
"""
import json
import sys

import mpmath as mp
import sympy as sp

mp.mp.dps = 30
root = int(sys.argv[1]) if len(sys.argv) > 1 else 0
a0 = mp.mpf(sys.argv[2]) if len(sys.argv) > 2 else mp.mpf("0.31")
b0 = mp.mpf(sys.argv[3]) if len(sys.argv) > 3 else mp.mpf("0.17")
dmax = int(sys.argv[4]) if len(sys.argv) > 4 else 12

D = json.load(open("data/foliations_7a.json"))
A_, B_, S1, S2 = sp.symbols("a b s1 s2")
pf = sp.lambdify((A_, B_, S1, S2), sp.sympify(D["roots"][root]), "mpmath")
cells = [(-1, -1), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 1)]
r2 = mp.sqrt(-2)


def F(a, y):
    b = y[0]
    z = {c: y[1 + k] for k, c in enumerate(cells)}
    s1 = r2 * z[(0, 1)] * z[(1, -1)] * z[(-1, -1)]
    s2 = r2 * z[(0, -1)] * z[(-1, 1)] * z[(1, 1)]
    bp = pf(a, b, s1, s2)
    return [bp] + [(c[0] + c[1] * bp) / (2 * z[c]) for c in cells]


y0 = [b0] + [mp.sqrt(1 + c[0] * a0 + c[1] * b0) for c in cells]
sol = mp.odefun(F, a0, y0)
npts = (dmax + 1) * (dmax + 2) // 2 + 25
pts = []
for k in range(npts):
    a = a0 + mp.mpf(k + 1) / (3 * npts)
    pts.append((a, sol(a)[0]))
print(f"root {root}, start ({a0}, {b0}), {npts} points on the leaf, b from {mp.nstr(pts[0][1], 8)} to {mp.nstr(pts[-1][1], 8)}")
for d in range(1, dmax + 1):
    mons = [(i, j) for i in range(d + 1) for j in range(d + 1 - i)]
    M = mp.matrix([[a**i * b**j for (i, j) in mons] for (a, b) in pts])
    sv = sorted(abs(x) for x in mp.svd_c(M, compute_uv=False))
    ratio = sv[0] / sv[1] if sv[1] != 0 else 0
    print(f"  degree {d}: {len(mons)} monomials; two smallest singular values {mp.nstr(sv[0], 3)}, {mp.nstr(sv[1], 3)}"
          f"  (ratio {mp.nstr(ratio, 3)})", flush=True)
