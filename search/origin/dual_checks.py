"""Exact checks for REPORT.md: the counterexample of section 1 and the dual picture of section 4.

Dual plane: the line a*m + b*S + c*D = 0 is the point [a : b : c]; in the chart a = 1 the cell line
of (i, j) is the grid point (i, j), and P0 = (1 : 0 : 0) is the line at infinity a = 0.

  1. Counterexample to "incidence suffices": (m : S : D) = (t(t-2)^2 : t(t^2-2) : t^2-2).
  2. Dictionary: the 20 crossing points are the lines through >= 2 grid points (8 with three, 12 with
     two); their 8 directions are the 8 coincidence lines.
  3. Conics through P0 tangent to five cell lines = parabolas through five grid points, no three
     collinear: none.
  4. Conics through P0 tangent to four cell lines = parabolas through four grid points, no three
     collinear: two per four-set over the algebraic closure; list of the rational smooth ones, with
     the number B of odd places, the rank r and the genus of the lift for every seven-cell set
     containing the four cells (Theorem C1 of search/low-degree).

Run:  python search/origin/dual_checks.py        (seconds; writes search/origin/dual_parabolas.json)
"""
import json
import os
from itertools import combinations

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
t = sp.symbols('t')


def collinear(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]) == 0


def general(points):
    return not any(collinear(*tr) for tr in combinations(points, 3))


def check_counterexample():
    m, S, D = t * (t - 2) ** 2, t * (t ** 2 - 2), t ** 2 - 2
    assert sp.gcd(sp.gcd(m, S), D) == 1
    # node at P0: S = D = 0 exactly at t^2 = 2, where m != 0; the two branches are conjugate
    assert sp.gcd(S, D) == t ** 2 - 2 and sp.rem(m, t ** 2 - 2) != 0
    # kept pair (0,0), (1,0): l l' = 2 * square
    assert sp.expand(m * (m + S) - 2 * (t * (t - 2) * (t - 1)) ** 2) == 0
    return 'ok: l_(0,0) * l_(1,0) = 2 * (t(t-1)(t-2))^2 on a cubic with a node at P0 (branches t = +-sqrt 2)'


def check_dictionary():
    lines = {}
    for p, q in combinations(GRID, 2):
        a = (p[1] - q[1], q[0] - p[0], p[0] * q[1] - q[0] * p[1])
        g = sp.igcd(*a)
        a = tuple(x // g for x in a)
        if next(x for x in a if x) < 0:
            a = tuple(-x for x in a)
        lines.setdefault(a, set()).update((p, q))
    triple = [L for L, pts in lines.items() if len(pts) == 3]
    double = [L for L, pts in lines.items() if len(pts) == 2]
    assert len(triple) == 8 and len(double) == 12
    directions = set()
    for L in lines:
        dx, dy = L[1], -L[0]            # direction vector of the affine line L[0] x + L[1] y + L[2] = 0
        if dx < 0 or (dx == 0 and dy < 0):
            dx, dy = -dx, -dy
        directions.add((dx, dy))
    assert len(directions) == 8
    # the line through grid points c, c' is the crossing point p of l_c, l_c' (as a line of the dual
    # plane), and p lies on the coincidence line (i - i') S + (j - j') D = 0
    for L, pts in lines.items():
        A, B, C = L                     # A*i + B*j + C = 0 for the grid points on it
        p = (C, A, B)                   # plane point (m : S : D) with m + i S + j D = 0 on these cells
        for (i, j) in pts:
            assert p[0] + i * p[1] + j * p[2] == 0
        (c1, c2) = sorted(pts)[:2]
        assert (c1[0] - c2[0]) * p[1] + (c1[1] - c2[1]) * p[2] == 0
    return 'ok: 8 triple + 12 double crossings = lines through grid points; 8 directions = 8 coincidence lines'


def conic_through(points):
    """Pencil/net of conics a x^2 + b x y + c y^2 + d x + e y + f through the points (nullspace)."""
    M = sp.Matrix([[x * x, x * y, y * y, x, y, 1] for x, y in points])
    return M.nullspace()


def smooth(co):
    a, b, c, d, e, f = co
    return sp.Matrix([[a, b / 2, d / 2], [b / 2, c, e / 2], [d / 2, e / 2, f]]).det() != 0


def check_five():
    n = 0
    hits = []
    for pts in combinations(GRID, 5):
        if not general(pts):
            continue
        n += 1
        (v,) = conic_through(pts)
        a, b, c = v[0], v[1], v[2]
        if b * b - 4 * a * c == 0 and smooth(list(v)):
            hits.append(pts)
    assert not hits
    return 'ok: %d five-sets with no three collinear, none on a parabola' % n


def lift_data(par, A):
    """par = (m, S, D) polynomials in t.  Returns (B, r, genus) for the kept set A."""
    places = {}
    for c in A:
        F = sp.Poly(par[0] + c[0] * par[1] + c[1] * par[2], t)
        for fac, e in F.factor_list()[1]:
            if e % 2:
                places.setdefault(fac.as_expr(), [0, set()])
                places[fac.as_expr()][0] = fac.degree()
                places[fac.as_expr()][1].add(c)
    deg = max(sp.Poly(par[0] + c[0] * par[1] + c[1] * par[2], t).degree() for c in A)
    odd_inf = {c for c in A if (deg - sp.Poly(par[0] + c[0] * par[1] + c[1] * par[2], t).degree()) % 2}
    Bn = sum(v[0] for v in places.values()) + (1 if odd_inf else 0)
    vecs = [v[1] for v in places.values()] + ([odd_inf] if odd_inf else [])
    # r = rank over F_2 of the differences of the cell rows of the cell x place incidence matrix
    A = sorted(A)
    rows = [[1 if c in v else 0 for v in vecs] for c in A]
    base = rows[0]
    r = rank_f2([[(x + y) % 2 for x, y in zip(rw, base)] for rw in rows[1:]])
    g = 0 if r == 0 else 1 + 2 ** (r - 2) * (Bn - 4)
    return Bn, r, int(g)


def rank_f2(rows):
    rows = [int(''.join(map(str, r)), 2) if r else 0 for r in rows]
    rank = 0
    while rows:
        piv = max(rows)
        rows.remove(piv)
        if piv == 0:
            continue
        rank += 1
        hb = piv.bit_length() - 1
        rows = [x ^ piv if x >> hb & 1 else x for x in rows]
    return rank


def check_four():
    out = []
    n4 = nrat = 0
    lam = sp.symbols('lam')
    for pts in combinations(GRID, 4):
        if not general(pts):
            continue
        n4 += 1
        v1, v2 = conic_through(pts)
        co = [v1[k] + lam * v2[k] for k in range(6)]
        disc = sp.Poly(sp.expand(co[1] ** 2 - 4 * co[0] * co[2]), lam)
        roots = sp.roots(disc, lam) if disc.degree() > 0 else {}
        cands = [r for r in roots if r.is_rational]
        # the member lam = oo of the pencil
        if (v2[1] ** 2 - 4 * v2[0] * v2[2]) == 0:
            cands.append(sp.oo)
        for r in cands:
            cc = [sp.nsimplify(x) for x in (list(v2) if r is sp.oo else [x.subs(lam, r) for x in co])]
            if not smooth(cc):
                continue
            nrat += 1
            a, b, c, d, e, f = cc
            # dual conic matrix in coordinates [1 : x : y] <-> [a0 : b0 : c0] = line a0 m + b0 S + c0 D
            Q = sp.Matrix([[f, d / 2, e / 2], [d / 2, a, b / 2], [e / 2, b / 2, c]])
            N = Q.adjugate()                      # the conic C in the plane (m, S, D): X^T N X = 0
            assert N[0, 0] == 0                   # C passes through P0 = (1, 0, 0)
            # parametrise C from P0: lines through P0 in direction (0, 1, t)
            X = sp.Matrix([sp.symbols('w'), 1, t])
            w = sp.symbols('w')
            eq = sp.Poly(sp.expand((X.T * N * X)[0, 0]), w)
            assert eq.degree() == 1
            wsol = sp.together(-eq.coeff_monomial(1) / eq.coeff_monomial(w))
            num, den = sp.fraction(wsol)
            par = (sp.expand(num), sp.expand(den), sp.expand(den * t))
            g0 = sp.gcd(sp.gcd(par[0], par[1]), par[2])
            par = tuple(sp.cancel(x / g0) for x in par)
            rec = {'tangent_cells': [list(p) for p in pts],
                   'dual_parabola': [str(x) for x in cc],
                   'conic_matrix': [[str(N[i, j]) for j in range(3)] for i in range(3)],
                   'lifts': []}
            rest = [c for c in GRID if c not in pts]
            for extra in combinations(rest, 3):
                A = list(pts) + list(extra)
                Bn, rr, gg = lift_data(par, A)
                rec['lifts'].append({'kept': [list(c) for c in sorted(A)], 'B': Bn, 'r': rr, 'genus': gg})
            out.append(rec)
    return n4, nrat, out


if __name__ == '__main__':
    print('1.', check_counterexample())
    print('2.', check_dictionary())
    print('3.', check_five())
    n4, nrat, recs = check_four()
    genera = sorted({l['genus'] for r in recs for l in r['lifts']})
    best = min((l['genus'], r['tangent_cells'], l['kept']) for r in recs for l in r['lifts'])
    print('4. %d four-sets with no three collinear; %d smooth rational parabolas; lift genera on seven '
          'cells: %s; least: %s' % (n4, nrat, genera, best))
    with open(os.path.join(HERE, 'dual_parabolas.json'), 'w') as fh:
        json.dump({'four_sets': n4, 'rational_smooth_parabolas': nrat, 'records': recs}, fh, indent=1)
