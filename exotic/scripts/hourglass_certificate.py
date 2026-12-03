"""Certificate: the hourglass surface is dominated by a product of two curves (exotic track).

Hourglass configuration: the seven cells l_(i,j) = m + iS + jD with (i,j) not in {(1,-1), (-1,1)}
(released: the two side cells of the middle row of the displayed square).

Over K = Q(zeta), zeta = primitive 6th root of unity (zeta^2 = zeta - 1), let
    E1: v1^2 = u1^3 - 1,          E2: v2^2 = u2 (u2^3 - 1)        (both have j = 0)
and define the rational map Phi: E1 x E2 -> P^2 by the binary quadratic form q = t0 Z^2 - t1 Z + t2 with
    t0 = u1^2 u2 - 2 u1 u2^2 + 1,   t1 = -2 v1 v2,   t2 = -(u1^2 u2^2 + u1 - 2 u2).
This script checks, with exact polynomial arithmetic modulo the curve equations:
  (A) for each 6th root of unity z:   u2 (u1 - z^2)(u2 - z^2) q(z) = -(u2 v1 (z^2 - u2) - z v2 (z^2 - u1))^2;
  (B) a K-linear change of coordinates (m:S:D) = M (t0:t1:t2) under which the six cells of the hourglass
      six-set T0 = {(+-1,0),(0,+-1),(1,1),(-1,-1)} are constant multiples of q(z_c) for six distinct 6th
      roots z_c, and the centre m is a constant multiple of t1;
  (C) Phi is dominant (its Jacobian has rank 2 at an explicit point).
Consequently every hourglass cell, pulled back by Phi, is (constant) x F(e1) x G(e2) x (square), with
    centre:  F = v1,  G = v2;      cell z:  F = u1 - z^2,  G = u2 (u2 - z^2),
which is the product-quotient structure described in exotic/REPORT.md.
Run:  REPO/.venv/bin/python exotic/scripts/hourglass_certificate.py      (sympy only; a few seconds)
"""
from sympy import symbols, groebner, expand, Matrix, Rational, simplify, sqrt, nsimplify, linsolve, S, rem

u1, v1, u2, v2, w = symbols('u1 v1 u2 v2 w')   # w = zeta, zeta^2 - zeta + 1 = 0
G = groebner([v1**2 - (u1**3 - 1), v2**2 - u2 * (u2**3 - 1), w**2 - w + 1],
             v1, v2, w, u1, u2, order='lex')


def red(expr):
    return G.reduce(expand(expr))[1]


def redw(expr):
    """reduce an expression polynomial in w (other symbols allowed) modulo w^2 - w + 1"""
    return expand(rem(expand(expr), w**2 - w + 1, w))


t0 = u1**2 * u2 - 2 * u1 * u2**2 + 1
t1 = -2 * v1 * v2
t2 = -(u1**2 * u2**2 + u1 - 2 * u2)


def q(z):
    return t0 * z**2 - t1 * z + t2


# (A)
roots6 = [red(w**k) for k in range(6)]
for k, z in enumerate(roots6):
    lhs = u2 * (u1 - z**2) * (u2 - z**2) * q(z)
    psi = u2 * v1 * (z**2 - u2) - z * v2 * (z**2 - u1)
    ok = red(lhs + psi**2) == 0
    print(f"(A) z = zeta^{k} = {z}:  identity holds: {ok}")
    assert ok

# (B) the change of coordinates.  Unknowns: M (3x3) and constants kappa.
# Cell (i,j) of T0 gets the 6th root z_(i,j) given by the hexagon order (1,1),(0,1),(-1,0),(-1,-1),(0,-1),(1,0)
hexagon = [(1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1), (1, 0)]
zc = {c: roots6[k] for k, c in enumerate(hexagon)}
Ms = symbols('M0:9')
M = Matrix(3, 3, Ms)
kap = symbols('k0:7')
eqs = []
for n, c in enumerate(hexagon):
    i, j = c
    row = Matrix([[1, i, j]]) * M
    z = zc[c]
    target = [z**2, -z, 1]
    for col in range(3):
        eqs.append(redw(row[0, col] - kap[n] * target[col]))
row0 = Matrix([[1, 0, 0]]) * M
for col, tv in enumerate([0, 1, 0]):
    eqs.append(row0[0, col] - kap[6] * tv)
# split each equation into its 1 and w components (coefficients in Q(w) are a + b w)
lin = []
for e in eqs:
    e = expand(e)
    lin.append(e.coeff(w, 0))
    lin.append(e.coeff(w, 1))
unknowns = list(Ms) + list(kap)
# allow unknowns in K: write each unknown as a + b w
ab = {x: symbols(f'{x}_a {x}_b') for x in unknowns}
lin2 = []
for e in eqs:
    e2 = expand(e.subs({x: ab[x][0] + ab[x][1] * w for x in unknowns}))
    e2 = redw(e2)
    lin2.append(expand(e2).coeff(w, 0))
    lin2.append(expand(e2).coeff(w, 1))
vars2 = [y for x in unknowns for y in ab[x]]
sol = linsolve(lin2, vars2)
sol = list(sol)[0]
free = sorted(set().union(*[s.free_symbols for s in sol]), key=str)
print("(B) solution space dimension over Q:", len(free), " free:", free)
# pick the free parameters so that kappa_centre = 1 (k6 = 1) if possible
subs = {f: 0 for f in free}
vals = [s.subs(subs) for s in sol]
if all(v == 0 for v in vals):
    subs = {f: (1 if n == 0 else 0) for n, f in enumerate(free)}
    vals = [s.subs(subs) for s in sol]
valK = {x: redw(vals[2 * n] + vals[2 * n + 1] * w) for n, x in enumerate(unknowns)}
MK = Matrix(3, 3, [valK[x] for x in Ms])
print("    M =", MK.tolist())
print("    kappa (T0 cells in hexagon order, then centre) =", [valK[x] for x in kap])
detM = redw(MK.det())
print("    det M =", detM)
assert detM != 0 and all(valK[x] != 0 for x in kap)
# verify: cell(i,j) o M == kappa * q(z) as forms in (t0,t1,t2), and centre == kappa * t1
T = symbols('T0 T1 T2')
mSD = MK * Matrix(T)
for n, c in enumerate(hexagon):
    i, j = c
    form = mSD[0] + i * mSD[1] + j * mSD[2]
    z = zc[c]
    assert redw(form - valK[kap[n]] * (T[0] * z**2 - T[1] * z + T[2])) == 0
assert redw(mSD[0] - valK[kap[6]] * T[1]) == 0
print("    verified: T0 cells are constant multiples of q(z_c); the centre is a constant multiple of t1")

# (C) dominance: Jacobian of the affine map (u1,u2) -> (t1/t0, t2/t0) on E1 x E2 (v's implicit)
import sympy as sp
pt = {u1: 2, u2: 3}
# local parameters u1, u2 (v1, v2 depend on them); d v/du = 3u^2/(2v) resp. (4u^3-1)/(2v)
v1v = sp.sqrt(2**3 - 1); v2v = sp.sqrt(3 * (3**3 - 1))
dv1 = 3 * u1**2 / (2 * v1); dv2 = (4 * u2**3 - 1) / (2 * v2)
def total(fexpr, var, dv, vv):
    return sp.diff(fexpr, var) + sp.diff(fexpr, vv) * dv
f1 = t1 / t0; f2 = t2 / t0
J = Matrix([[total(f1, u1, dv1, v1), total(f1, u2, dv2, v2)],
            [total(f2, u1, dv1, v1), total(f2, u2, dv2, v2)]])
Jv = J.subs({v1: v1v, v2: v2v}).subs(pt)
d = sp.nsimplify(sp.simplify(Jv.det()))
print("(C) Jacobian determinant at u1=2, u2=3:", d, "(nonzero: Phi is dominant)")
assert d != 0
print("ALL CHECKS PASSED")
