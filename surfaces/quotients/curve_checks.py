"""Exact identity checks used in REPORT.md (sympy).

1. Duplication on E : y^2 = x^3 - x:  x(2Q) - e = h_e(Q)^2 with
   h_e = (x^2 - 2 e x + 1 - 2 e^2) / (2y), e in {0, 1, -1}   (Proposition 4).
2. Carlson's conic 3m^2 = 4(S^2 + SD + D^2) (tangent to the six lines of the
   hexagon B = complement of the dual line i = -j):
   3(m^2 - S^2) = (S + 2D)^2, 3(m^2 - D^2) = (2S + D)^2, 3(m^2 - (S+D)^2) = (S - D)^2.
3. b-values (Lemma 6) of Carlson's conic for every cell set A containing the
   hexagon, from a rational parametrisation of the conic.
Run: python curve_checks.py
"""
from itertools import combinations

import sympy as sp

x, y, m, S, D, t = sp.symbols('x y m S D t')

# 1
for e in (0, 1, -1):
    h = (x**2 - 2 * e * x + 1 - 2 * e**2) / (2 * y)
    x2 = (x**2 + 1)**2 / (4 * (x**3 - x))
    assert sp.simplify((x2 - e - h**2).subs(y**2, x**3 - x).subs(y, sp.sqrt(x**3 - x))) == 0
print('1. duplication identities OK')

# 2
conic = 3 * m**2 - 4 * (S**2 + S * D + D**2)
for a, sq in ((S, S + 2 * D), (D, 2 * S + D), (S + D, S - D)):
    assert sp.expand(3 * (m**2 - a**2) - sq**2 - conic) == 0
print('2. opposite-pair identities on Carlson\'s conic OK')

# 3  rational parametrisation through (m, S, D) = (2, 1, 1)
p0 = sp.Matrix([2, 1, 1])
direction = sp.Matrix([0, 1, t])
s = sp.symbols('s')
pt = p0 + s * direction
sol = sp.solve(conic.subs({m: pt[0], S: pt[1], D: pt[2]}), s)
s1 = [r for r in sol if r != 0][0]
P = [sp.factor(sp.together(c.subs(s, s1))) for c in pt]
den = sp.lcm([sp.fraction(c)[1] for c in P])
P = [sp.factor(sp.cancel(c * den)) for c in P]
assert sp.simplify(conic.subs({m: P[0], S: P[1], D: P[2]})) == 0
print('3. parametrisation (m, S, D) =', P)
cells = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
hexagon = [c for c in cells if c[0] != -c[1] or c == (0, 0)]
hexagon = [c for c in cells if c not in [(-1, 1), (0, 0), (1, -1)]]
L = {c: sp.expand(P[0] + c[0] * P[1] + c[1] * P[2]) for c in cells}


def b_value(A):
    """Number of points of P^1_t (incl. infinity) with non-constant parity vector."""
    polys = [sp.Poly(L[c], t) for c in A]
    facs = set()
    for p in polys:
        for q, _ in p.factor_list()[1]:
            facs.add(q.monic())
    b = 0
    for q in facs:
        vec = []
        for p in polys:
            k, r = 0, p
            while r.rem(q).is_zero:
                r = r.quo(q)
                k += 1
            vec.append(k % 2)
        if len(set(vec)) > 1:
            b += q.degree()
    degs = [p.degree() for p in polys]
    dmax = max(degs)
    vec = [(dmax - d) % 2 for d in degs]
    if len(set(vec)) > 1:
        b += 1
    return b


assert b_value(hexagon) == 0
for extra in range(1, 4):
    for add in combinations([(-1, 1), (0, 0), (1, -1)], extra):
        print(f"   hexagon + {add}: b = {b_value(hexagon + list(add))}")

# 4. Bremner's eight-square example over Q(sqrt 3) (Acta Arith. 99 (2001), (2)) lies on
#    Carlson's conic: centre 532, m + S = (22 + 4 sqrt3)^2, m + D = (5 + 13 sqrt3)^2.
r3 = sp.sqrt(3)
mB = sp.Integer(532)
SB = sp.expand((22 + 4 * r3)**2 - mB)
DB = sp.expand((5 + 13 * r3)**2 - mB)
assert sp.expand(conic.subs({m: mB, S: SB, D: DB})) == 0
board = {(i, j): sp.expand(mB + i * SB + j * DB) for i in (-1, 0, 1) for j in (-1, 0, 1)}
listed = {(1, 0): (22 + 4 * r3)**2, (-1, -1): (17 - 9 * r3)**2, (0, 1): (5 + 13 * r3)**2,
          (-1, 1): (23 - r3)**2, (1, -1): (23 + r3)**2, (0, -1): (5 - 13 * r3)**2,
          (1, 1): (17 + 9 * r3)**2, (-1, 0): (22 - 4 * r3)**2}
assert all(sp.expand(board[c] - listed[c]) == 0 for c in listed)
print('4. Bremner\'s Q(sqrt3) eight-square example: S =', SB, ', D =', DB, ', on Carlson\'s conic')
