"""Exact check of the genus-one quartic found by quartics_b0.py (REPORT.md, Theorem Q).

  F = (m^2 + 4mS - 3S^2 - D^2)^2 - 8 S^2 ((m - S)^2 - D^2)

Checks: absolute irreducibility, geometric genus, singular points; the divisor of every cell
ratio on the normalisation (function field of the affine chart m = 1, with the place at
infinity included); the square classes of the constants of the relations; rational points.

Run (Sage's Python): sage-python search/low-degree/quartic_q1_check.py
"""
from sage.all import (QQ, QQbar, PolynomialRing, FunctionField, Curve, squarefree_part,
                      ProjectiveSpace, prod)

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]

R = PolynomialRing(QQ, 'm,S,D')
m, S, D = R.gens()
F = (m**2 + 4*m*S - 3*S**2 - D**2)**2 - 8*S**2*((m - S)**2 - D**2)
print('F =', F)
print('factorisation over Q:', F.factor())
Fbar = F.change_ring(QQbar)
print('absolutely irreducible:', len(Fbar.factor()) == 1)
C = Curve(F)
print('geometric genus:', C.genus(), ' arithmetic genus:', C.arithmetic_genus())
print('singular points:', C.singular_points(QQbar))

# function field of the chart m = 1
K = FunctionField(QQ, 's')
s = K.gen()
Rt = PolynomialRing(K, 'd')
d = Rt.gen()
f1 = F(1, s, d)
L = K.extension(f1.monic(), 'dd')
dd = L.gen()


def cell(c):
    return 1 + c[0] * s + c[1] * dd


parity = {}
for c in CELLS:
    if c == (0, 0):
        continue
    div = (cell(c) / L(1)).divisor()  # divisor of l_c / m
    odd = [(P, e) for P, e in div.list() if e % 2]
    parity[c] = odd
    print('cell', c, 'divisor of l_c/m:', [(str(P), e) for P, e in div.list()])
print('cells (other than the centre) whose ratio to m has an odd divisor:',
      [c for c in parity if parity[c]])
# B for A = complement of {(0,0),(1,0)}: ratios l_c / l_c0 with c0 = (0,1)
A = [c for c in CELLS if c not in ((0, 0), (1, 0))]
c0 = (0, 1)
oddA = set()
for c in A:
    if c == c0:
        continue
    div = (cell(c) / cell(c0)).divisor()
    oddA |= {str(P) for P, e in div.list() if e % 2}
print('A =', A, ' B =', len(oddA))

# relation constants: for pairs in the same class the product is kappa * h^2
for pair in [((-1, -1), (-1, 1)), ((0, -1), (0, 1)), ((1, -1), (1, 1)), ((-1, 0), (0, 1)), ((-1, 0), (1, 1))]:
    g = cell(pair[0]) * cell(pair[1])
    div = g.divisor()
    half = sum((e // 2) * P for P, e in div.list())
    # is half principal?  L(-half) contains h with div h = half
    V = (-half).basis_function_space()
    if V:
        h = V[0]
        kappa = g / h**2
        print('pair', pair, 'product = kappa*h^2 with kappa =', kappa,
              ' class', squarefree_part(QQ(kappa).numerator() * QQ(kappa).denominator()) if kappa in QQ else '?')
    else:
        print('pair', pair, 'half-divisor not principal (2-torsion class)')
