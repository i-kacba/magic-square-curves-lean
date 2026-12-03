"""Exact verification of the rational curve on the seven-square surface X_{A2}
found by kummer_gauss.sage (type b, (phi0 : phi1) = (1 : 2i)).

Configuration A2: all cells except m+S-D and m+S+D.  Its six-subset
{m-S+jD, m+jD : j = -1, 0, 1} consists of two parallel progressions (rows
i = -1, 0 of the dual grid), and the seventh cell is m+S = 2m - (m-S).

The curve: X = x(P), X' = -x(2P) on E : y^2 = x^3 - x, i.e. X' = -R2(X) with
R2(x) = (x^2+1)^2 / (4x(x^2-1)), and the board (m, S, D) = (X, X - X', 1).
Parametrised by u = x(Q), P = 2Q:  X = R2(u).

Claims checked here (exact, sympy):
  (1) the identity 2X + R2(X) = (3X^2-1)^2 / (4X(X^2-1));
  (2) along the curve, every one of the seven cells of A2 is a square in Q(i)(u)
      times the common factor 4u(u^2-1)  (rows m+jD and the cell m+S: squares in
      Q(u); row m-S+jD: minus squares in Q(u));
  (3) the nine entries are pairwise distinct and non-zero as functions of u;
  (4) the plane image is the quartic 4m(m^2-D^2)(m-S) + (m^2+D^2)^2 = 0 with
      (m : S : D) as above, and sample boards.
Run: python curve_A2.py
"""
from fractions import Fraction

import sympy as sp

u, m, S, D = sp.symbols('u m S D')


def R2(x):
    return (x**2 + 1)**2 / (4 * x * (x**2 - 1))


X = sp.cancel(R2(u))
Xp = sp.cancel(-R2(X))

# (1)
x = sp.symbols('x')
assert sp.simplify(2 * x + R2(x) - (3 * x**2 - 1)**2 / (4 * x * (x**2 - 1))) == 0

# board (m, S, D) = (X, X - X', 1)
mm, SS, DD = X, sp.cancel(X - Xp), sp.Integer(1)
cell = {(i, j): sp.cancel(mm + i * SS + j * DD) for i in (-1, 0, 1) for j in (-1, 0, 1)}
A2 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1) if (i, j) not in [(1, -1), (1, 1)]]
kappa = 4 * u * (u**2 - 1)


def square_root_in_Qu(f):
    """Return g with g^2 = f in Q(u), or None."""
    f = sp.cancel(f)
    n, d = sp.fraction(f)
    out = []
    for poly in (n, d):
        P = sp.Poly(poly, u)
        c, facs = P.factor_list()
        if any(e % 2 for _, e in facs):
            return None
        cq = sp.Rational(c)
        r = sp.sqrt(cq)
        if not r.is_rational:
            return None
        g = r
        for q, e in facs:
            g *= q.as_expr()**(e // 2)
        out.append(g)
    return out[0] / out[1]


roots = {}
for c in A2:
    f = sp.cancel(cell[c] * kappa)
    g = square_root_in_Qu(f)
    sign = 1
    if g is None:
        g = square_root_in_Qu(-f)
        sign = -1
    assert g is not None, c
    roots[c] = (sign, sp.factor(g))
    print(f"cell {c}: kappa * cell = {'+' if sign > 0 else '-'}({roots[c][1]})^2")
assert all(roots[c][0] == -1 for c in A2 if c[0] == -1)
assert all(roots[c][0] == 1 for c in A2 if c[0] != -1)

# (3) distinct and non-zero
vals = list(cell.values())
for a in range(9):
    assert vals[a] != 0
    for b in range(a + 1, 9):
        assert sp.cancel(vals[a] - vals[b]) != 0
print('nine entries pairwise distinct and non-zero as functions of u')

# (4) plane equation: X = m/D, X' = m/D - S/D, relation X' = -R2(X)
Xm, Xpm = m / D, (m - S) / D
quartic = sp.expand(sp.cancel((Xpm + R2(Xm)) * 4 * m * (m**2 - D**2) / D**3) * D**4)
quartic = sp.factor(quartic)
print('plane image:', quartic, '= 0')
assert sp.simplify(quartic.subs({m: mm, S: SS, D: DD})) == 0

# sample boards: integer boards proportional to the curve point at u = 2, 3, 5
for uu in (2, 3, 5, Fraction(1, 2)):
    vals = {c: sp.Rational(cell[c].subs(u, sp.Rational(uu))) for c in cell}
    den = sp.ilcm(*[v.q for v in vals.values()])
    k = sp.Rational(kappa.subs(u, sp.Rational(uu)))
    # scale by kappa(u) * den^2 so that the seven cells become +- squares of rationals
    sc = {c: vals[c] * k * den**2 for c in vals}
    g = sp.igcd(*[sp.Rational(v).p for v in sc.values()])
    sc = {c: v / g for c, v in sc.items()}
    print(f"u = {uu}:", {c: sc[c] for c in sorted(sc)})
