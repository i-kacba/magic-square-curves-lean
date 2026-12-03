"""The genus-7 lifts defined over Q of the relation curves 012, 021, 102 to seven-square surfaces.

For each relation curve (a rational quartic with an explicit parametrisation by binary forms in
(x:u)) and each seven-cell set A on which its lift has genus 7 with components over Q
(REPORT.md section 7), this script
  * writes the lift explicitly: Y : z_i^2 = l_{c_i}(x,u) l_{c0}(x,u), i = 1, 2, 3, over P^1, a
    (Z/2)^3-cover; every other cell of A is then a square times a square constant;
  * lists its seven quotients by index-2 subgroups, y^2 = (odd part of a product of the z_i^2),
    with their genera (three conics, one genus-one quartic, three genus-two sextics);
  * decides local solubility of the conics (PARI qfsolve) and computes the genus-one quotient's
    Jacobian and rank bounds (PARI ellrank);
  * writes genus7.json for the point search and the Chabauty step.
Exact (SymPy, PARI).  Run: .venv/bin/python -B search/catalogue-lifts/genus7.py
"""
import itertools
import json
import os
from fractions import Fraction

import cypari2
import sympy as sp

pari = cypari2.Pari()
pari.allocatemem(500 * 10**6, silent=True)
HERE = os.path.dirname(os.path.abspath(__file__))
x, u = sp.symbols('x u')
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
BOARD = [[(1, 0), (-1, -1), (0, 1)], [(-1, 1), (0, 0), (1, -1)], [(0, -1), (1, 1), (-1, 0)]]

# parametrisations (m, S, D) of the relation curves (prior/heights seven_marks.py, part 4), homogenised
PARAM = {
    '012': ((x**2 + u**2)**2, 3*x**4 - 6*x**2*u**2 - u**4, 4*x*u*(x**2 - u**2)),
    '021': (4*x**2*(x**2 - u**2), -3*x**4 + 6*x**2*u**2 + u**4, 4*x*u*(x**2 - u**2)),
    '102': (5*x**4 - 2*x**2*u**2 + u**4, 3*x**4 - 6*x**2*u**2 - u**4, 8*x*u*(x**2 - u**2)),
}
EQUATION = {   # prior/heights/curves.json
    '012': '-D^4 - 2*D^2*S^2 - 8*D^2*S*m - 6*D^2*m^2 - S^4 + 6*S^2*m^2 + 8*S*m^3 + 3*m^4',
    '021': '-D^4 - 4*D^2*S*m - 6*D^2*m^2 + 4*S*m^3 + 3*m^4',
    '102': None,
}
# seven-cell sets with a genus-7 lift over Q (masks, from lifts.json)
SETS = {
    '012': ['X.X/.XX/XXX', 'X.X/XXX/XX.', 'XXX/.XX/XX.'],
    '021': ['X.X/.XX/XXX', 'X.X/XXX/XX.', 'XXX/.XX/XX.'],
    '102': ['XX./X.X/XXX', 'XX./XXX/.XX', 'XXX/X.X/.XX'],
}
CONFIG = {'X.X/.XX/XXX': '7d', 'X.X/XXX/XX.': '7b', 'XXX/.XX/XX.': '7b',
          'XX./X.X/XXX': '7g', 'XX./XXX/.XX': '7a', 'XXX/X.X/.XX': '7g'}


def cells_of(mask):
    return [BOARD[r][c] for r, row in enumerate(mask.split('/')) for c, ch in enumerate(row) if ch == 'X']


def sqf_int(q):
    q = Fraction(q)
    n = q.numerator * q.denominator
    return int(pari.core(n))


def factor_form(F):
    """(constant, [(irreducible primitive form, multiplicity)]) over Q, leading coefficients positive."""
    c, fl = sp.factor_list(sp.expand(F), x, u)
    out = []
    for f, e in fl:
        P = sp.Poly(f, x, u)
        if P.coeffs()[0] < 0:
            f = -f
            if e % 2:
                c = -c
        out.append((sp.expand(f), e))
    return sp.Rational(c), out


def odd_part(F):
    """F = const * square * odd, odd squarefree primitive; returns (squarefree class of const, odd)."""
    c, fl = factor_form(F)
    odd = sp.Integer(1)
    for f, e in fl:
        if e % 2:
            odd *= f
    return sqf_int(c), sp.expand(odd)


def degree(F):
    return sp.Poly(F, x, u).total_degree() if F != 1 else 0


def analyse(name, mask):
    m, S, D = PARAM[name]
    A = cells_of(mask)
    L = {c: sp.expand(m + c[0]*S + c[1]*D) for c in A}
    c0 = A[0]
    # ratios l_c l_c0 -> (class, odd part); pick a basis of three
    data = {c: odd_part(L[c] * L[c0]) for c in A if c != c0}
    supp = sorted({str(f) for c in data for f, e in factor_form(data[c][1])[1]})
    def vec(c):
        fs = {str(f) for f, e in factor_form(data[c][1])[1]}
        par = 0
        # point at infinity: odd if degree of the odd part ... forms are homogeneous of even degree
        for k, s in enumerate(supp):
            if s in fs:
                par |= 1 << k
        return par
    basis, bvec = [], []
    for c in data:
        v = vec(c)
        span = {0}
        for w in bvec:
            span |= {s ^ w for s in span}
        if v not in span:
            basis.append(c)
            bvec.append(v)
    assert len(basis) == 3, (name, mask, len(basis))
    # all cells: express as product of basis classes; constant must be a square (field Q)
    rel = []
    for c in data:
        if c in basis:
            continue
        v = vec(c)
        for coeffs in itertools.product((0, 1), repeat=3):
            w = 0
            for a, bv in zip(coeffs, bvec):
                if a:
                    w ^= bv
            if w == v:
                prod = L[c] * L[c0]
                for a, b in zip(coeffs, basis):
                    if a:
                        prod *= L[b] * L[c0]
                k, o = odd_part(prod)
                assert o == 1, (name, mask, c)
                rel.append({'cell': c, 'combination': [b for a, b in zip(coeffs, basis) if a], 'kappa': k})
                break
    # quotients
    quots = []
    for coeffs in itertools.product((0, 1), repeat=3):
        if not any(coeffs):
            continue
        prod = sp.Integer(1)
        for a, b in zip(coeffs, basis):
            if a:
                prod *= L[b] * L[c0]
        k, o = odd_part(prod)
        dg = degree(o)
        quots.append({'subset': [b for a, b in zip(coeffs, basis) if a], 'kappa': k, 'odd': str(o),
                      'degree': dg, 'genus': max(dg // 2 - 1, 0) if dg else -1})
    return {'curve': name, 'mask': mask, 'config': CONFIG[mask], 'cells': A, 'c0': c0,
            'forms': {str(c): str(L[c]) for c in A}, 'basis': basis,
            'equations': ['z%d^2 = (%s) * (%s)' % (i + 1, L[b], L[c0]) for i, b in enumerate(basis)],
            'relations': rel, 'quotients': quots}


def conic_soluble(kappa, w):
    """kappa * w(x, u) = y^2 for a binary quadratic w: rational point?"""
    P = sp.Poly(sp.expand(w), x, u)
    a, b, c = (sp.Rational(P.coeff_monomial(mon)) for mon in (x**2, x*u, u**2))
    M = [[kappa*a, kappa*b/2, 0], [kappa*b/2, kappa*c, 0], [0, 0, -1]]
    den = sp.ilcm(*[sp.Rational(e).q for row in M for e in row])
    G = pari.matrix(3, 3, [int(2*den*e) for row in M for e in row])
    sol = pari.qfsolve(G)
    return pari.type(sol) != 't_INT', (str(sol) if pari.type(sol) != 't_INT' else 'insoluble at ' + str(sol))


def quartic_data(kappa, w):
    """y^2 = kappa w(x,1): points of small height, Jacobian, rank bounds."""
    q = sp.Poly(sp.expand(kappa * w.subs(u, 1)), x)
    coeffs = [int(cf) for cf in q.all_coeffs()]
    pol = pari('Pol(%s)' % coeffs)
    pts = pari.hyperellratpoints(pol, 10**4)
    E = pari.ellinit(pari.ellfromeqn(pari('y^2 - (%s)' % str(pol).replace('x', 'x'))))
    Em = pari.ellminimalmodel(E)
    rk = pari.ellrank(Em)
    return {'points_height_1e4': [str(p) for p in pts], 'jacobian_a_invariants': [str(a) for a in [Em[i] for i in range(5)]],
            'conductor': str(pari.ellglobalred(Em)[0]), 'rank_bounds': [int(rk[0]), int(rk[1])],
            'torsion': str(pari.elltors(Em)[0])}


def main():
    out = []
    for name in PARAM:
        if EQUATION[name]:
            m, S, D = PARAM[name]
            ms, Ss, Ds = sp.symbols('m S D')
            F = sp.sympify(EQUATION[name].replace('^', '**'), locals={'m': ms, 'S': Ss, 'D': Ds})
            assert sp.expand(F.subs({ms: m, Ss: S, Ds: D}, simultaneous=True)) == 0
        for mask in SETS[name]:
            r = analyse(name, mask)
            print('== %s on %s %s  basis %s  c0 %s' % (name, r['config'], mask, r['basis'], r['c0']))
            for q in r['quotients']:
                if q['genus'] == 0:
                    ok, info = conic_soluble(q['kappa'], sp.sympify(q['odd'], locals={'x': x, 'u': u}))
                    q['conic_point'] = ok
                    q['conic_info'] = info
                elif q['genus'] == 1:
                    q.update(quartic_data(q['kappa'], sp.sympify(q['odd'], locals={'x': x, 'u': u})))
                print('   genus %2d  y^2 = %3d * (%s)  %s' % (q['genus'], q['kappa'], q['odd'],
                      {k: q[k] for k in q if k in ('conic_point', 'rank_bounds', 'torsion', 'conductor',
                                                   'points_height_1e4')}))
            out.append(r)
    json.dump(out, open(os.path.join(HERE, 'genus7.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
