"""Explicit models of the five degree-four seven-line K3 quotients of 7b
(Bremner's configuration, Bremner's coordinates; PART2.md, section 3.2).

For each quotient Y = Y_W (r = 4, Q4 points P1, P2 on the cell line M):
  * coordinates u, v on the pencils at P1, P2: l1(u) = a1 + u a2, l2(v) = b1 + v b2;
  * every cell as the bilinear form det(c, l1(u), l2(v)) in (u, v);
  * the four generators f_T (T in a basis of W) of the function field of Y over
    P^1_u x P^1_v (Y: y_T^2 = f_T), and the two remaining functions g1 = l_M/l_a1,
    g2 = l_M/l_b1 with X_A = Y(sqrt g1, sqrt g2) (Proposition 11);
  * u_M, v_M (the special fibres), alpha_i, beta_j, and Bremner's point (u0, v0)
    with the values of all functions there (all f_T, g1, g2 must be squares).
Output: sevenline_models.txt and sevenline_models.json (machine-readable, for
the Picard track).  Run: python sevenline_models.py
"""
import json
import os
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
PBR = (180625, -41496, 138600)
A_BR = [c for c in CELLS if c not in [(-1, 0), (-1, 1)]]
u, v = sp.symbols('u v')


def name(c):
    s = 'm'
    if c[0]:
        s += '+S' if c[0] > 0 else '-S'
    if c[1]:
        s += '+D' if c[1] > 0 else '-D'
    return s


def vec(c):
    return sp.Matrix([1, c[0], c[1]])


# (lines through P1, lines through P2, M, basis of W as lists of cells): sevenline_k3_7b.txt
CASES = [
    ([(-1, -1), (0, -1), (1, -1)], [(1, -1), (1, 0), (1, 1)], (1, -1),
     [[(-1, -1), (0, -1)], [(0, 0), (0, 1)], [(1, 0), (1, 1)], [(-1, -1), (0, 0), (1, -1), (1, 0)]]),
    ([(-1, -1), (0, 0), (1, 1)], [(0, -1), (0, 0), (0, 1)], (0, 0),
     [[(0, -1), (0, 1)], [(1, -1), (1, 0)], [(-1, -1), (1, 1)], [(-1, -1), (0, -1), (0, 0), (1, -1)]]),
    ([(-1, -1), (0, -1), (1, -1)], [(0, -1), (0, 0), (0, 1)], (0, -1),
     [[(0, 0), (0, 1)], [(-1, -1), (1, -1)], [(1, 0), (1, 1)], [(-1, -1), (0, -1), (0, 0), (1, 0)]]),
    ([(-1, -1), (0, -1), (1, -1)], [(-1, -1), (0, 0), (1, 1)], (-1, -1),
     [[(0, -1), (1, -1)], [(0, 1), (1, 0)], [(0, 0), (1, 1)], [(-1, -1), (0, -1), (0, 0), (0, 1)]]),
    ([(-1, -1), (0, 0), (1, 1)], [(1, -1), (1, 0), (1, 1)], (1, 1),
     [[(-1, -1), (0, 0)], [(0, -1), (0, 1)], [(1, -1), (1, 0)], [(-1, -1), (0, -1), (1, -1), (1, 1)]]),
]


def is_square_rational(q):
    q = sp.Rational(q)
    return q >= 0 and sp.sqrt(q).is_rational


def main():
    out, js = [], []
    for k, (L1, L2, Mc, Wb) in enumerate(CASES):
        a = [c for c in L1 if c != Mc]
        b = [c for c in L2 if c != Mc]
        cc = [c for c in A_BR if c not in L1 and c not in L2]
        l1 = vec(a[0]) + u * vec(a[1])
        l2 = vec(b[0]) + v * vec(b[1])
        pt = l1.cross(l2)
        cell = {c: sp.expand((vec(c).T * pt)[0]) for c in A_BR}
        uM = sp.solve(sp.Matrix.hstack(l1, vec(Mc)).T.rank() and (l1.cross(vec(Mc)))[0], u)
        uM = [r for r in sp.solve(list(l1.cross(vec(Mc))), u, dict=True)][0][u]
        vM = [r for r in sp.solve(list(l2.cross(vec(Mc))), v, dict=True)][0][v]
        # Bremner's point: u0 with l1(u0) through P_Br, v0 likewise
        P = sp.Matrix(PBR)
        u0 = sp.solve((l1.T * P)[0], u)[0]
        v0 = sp.solve((l2.T * P)[0], v)[0]
        fT = [sp.factor(sp.prod([cell[c] for c in T])) for T in Wb]
        g1 = sp.factor(cell[Mc] / cell[a[0]])
        g2 = sp.factor(cell[Mc] / cell[b[0]])
        vals = {name(c): cell[c].subs({u: u0, v: v0}) for c in A_BR}
        scale = vals[name(A_BR[0])]
        # all cells at Bremner's point are a common factor times squares
        common = all(is_square_rational(sp.Rational(x) / scale * (1 if True else 1)) or
                     is_square_rational(sp.Rational(x) * scale) for x in vals.values())
        out.append('=' * 78)
        out.append(f"case {k + 1}: M = {name(Mc)}; P1-lines a = {[name(x) for x in a]}; "
                   f"P2-lines b = {[name(x) for x in b]}; others c = {[name(x) for x in cc]}")
        out.append(f"   l1(u) = {name(a[0])} + u * {name(a[1])},  l2(v) = {name(b[0])} + v * {name(b[1])}")
        out.append(f"   u_M = {uM}, v_M = {vM}")
        for c in A_BR:
            out.append(f"   cell {name(c):7s} = {sp.factor(cell[c])}")
        for T, f in zip(Wb, fT):
            out.append(f"   W: y^2 = {f}    ({', '.join(name(c) for c in T)})")
        out.append(f"   remaining: g1 = l_M/l_a1 = {g1},   g2 = l_M/l_b1 = {g2}")
        out.append(f"   Bremner's point: (u0, v0) = ({u0}, {v0});  g1 = {g1.subs({u: u0, v: v0})} "
                   f"(square: {is_square_rational(g1.subs({u: u0, v: v0}))}), g2 = {g2.subs({u: u0, v: v0})} "
                   f"(square: {is_square_rational(g2.subs({u: u0, v: v0}))})")
        out.append(f"      f_T at Bremner squares: {[is_square_rational(f.subs({u: u0, v: v0})) for f in fT]}")
        js.append(dict(case=k + 1, M=name(Mc), a=[name(x) for x in a], b=[name(x) for x in b],
                       c=[name(x) for x in cc], uM=str(uM), vM=str(vM),
                       cells={name(c): str(sp.factor(cell[c])) for c in A_BR},
                       W=[[name(c) for c in T] for T in Wb], fT=[str(f) for f in fT],
                       g1=str(g1), g2=str(g2), bremner=[str(u0), str(v0)]))
    txt = '\n'.join(out)
    print(txt)
    open(os.path.join(HERE, 'sevenline_models.txt'), 'w').write(txt + '\n')
    json.dump(js, open(os.path.join(HERE, 'sevenline_models.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
