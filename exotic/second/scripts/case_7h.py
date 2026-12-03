"""The census curve with Y^2 = 0 (a genus-one conic lift on 7h) as a fibre of a genus-5 fibration.

PART2.md, section 1.3. Exact (sympy). Steps:
 1. the conic C0: 49D^2 + 226DS - 450Dm + 49S^2 - 450Sm + 657m^2 = 0 and its parametrisation (census);
    the four cells of A that are tangent to C0 (T) and the three others (E);
 2. T has no collinear triple; the quadric relation sum_{c in T} lam_c x_c^2 = 0, the square class of
    prod lam_c (field of the two rulings) and the del Pezzo character c_T of ns_field.json;
 3. the span of the lifted component Y in P^6: the coordinates x_c (c in T) restrict to scalar multiples
    of linear forms in the parameter, the x_c (c in E) to square roots of independent non-square
    quadratics, so Y spans a P^4 and h^0(K - Y) = 2; Riemann-Roch then gives h^0(O(Y)) >= 2;
 4. the pencil of conics tangent to the four lines of T (a pencil of dual conics through four points);
    its members whose lifts to X_A have geometric genus <= 1: tangent to one line of E (B = 4), or
    through two crossing points of E-lines (B = 4), or one crossing point and tangent to the third
    line (B = 3); each with its parameter value and whether it is rational.

Run from the repository root: .venv/bin/python exotic/second/scripts/case_7h.py   (about 10 s)
Output: exotic/second/data/case_7h.json
"""
import json
import os
from itertools import combinations

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
m, S, D, t, u, lam = sp.symbols('m S D t u lam')


def sqf(x):
    x = sp.Rational(x)
    n = x.p * x.q
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


recs = json.load(open(os.path.join(ROOT, 'search', 'low-degree', 'census.json')))['records']
rec = next(r for r in recs if r['k'] == 7 and r.get('equation', '') and r['equation'].startswith('49*D**2 + 226'))
A = [tuple(c) for c in rec['cells']]
phi = [sp.sympify(x, locals={'t': t, 'u': u}) for x in rec['param']]
cell = lambda c, X: X[0] + c[0] * X[1] + c[1] * X[2]
T, E, info = [], [], {}
for c in A:
    f = sp.factor(sp.expand(cell(c, phi)))
    const, fac = sp.factor_list(sp.expand(cell(c, phi)), t, u)
    if all(e % 2 == 0 for _, e in fac):
        T.append(c)
        info[str(c)] = ('square', sqf(const))
    else:
        E.append(c)
        info[str(c)] = ('odd', str(f))
print('tangent cells T =', T, '| other cells E =', E)
V = lambda c: (1, c[0], c[1])
assert all(sp.Matrix([V(a), V(b), V(c)]).det() != 0 for a, b, c in combinations(T, 3))
lamv = sp.Matrix([V(c) for c in T]).T.nullspace()[0]
lamv = lamv * sp.lcm([x.q for x in lamv])
disc = sqf(sp.prod(lamv))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
ns = json.load(open(os.path.join(ROOT, 'exotic', 'second', 'data', 'ns_field.json')))
key = ','.join(str(CELLS.index(c)) for c in sorted(T, key=CELLS.index))
cT = ns['dP_characters'][key]
print('quadric relation lambda =', list(lamv), '| square class of prod lambda =', disc, '| c_T =', cT)

# 3. span of Y: the four T-coordinates are sqrt(kappa_c) * (linear form); the E-coordinates are square
# roots of quadratics with distinct odd parts.  Rank of the linear forms:
lin = []
for c in T:
    const, fac = sp.factor_list(sp.expand(cell(c, phi)), t, u)
    g = sp.prod([b ** (e // 2) for b, e in fac])
    lin.append([sp.Poly(g, t, u).coeff_monomial(t), sp.Poly(g, t, u).coeff_monomial(u)])
rank_T = sp.Matrix(lin).rank()
odd_parts = set()
for c in E:
    const, fac = sp.factor_list(sp.expand(cell(c, phi)), t, u)
    odd_parts.add(tuple(sorted(str(b) for b, e in fac if e % 2)))
span_dim = rank_T + len(E)          # Kummer: sqrt(q_e), sqrt(q_f), sqrt(q_g) independent of the rest
print('rank of the T-coordinates on Y:', rank_T, '| distinct odd parts of the E-cells:', len(odd_parts),
      '| Y spans a P^%d, h^0(K - Y) = %d' % (span_dim - 1, 7 - span_dim))
chi = 8 + (0 - 8) // 2
print('Riemann-Roch: chi(O(Y)) =', chi, '=> h^0(O(Y)) >=', chi - (7 - span_dim))

# 4. the pencil of conics tangent to the four lines of T: dual conics through the four points V(c)
a = sp.symbols('a0:6')
Q = sp.Matrix([[a[0], a[1], a[2]], [a[1], a[3], a[4]], [a[2], a[4], a[5]]])
conds = [(sp.Matrix([V(c)]) * Q * sp.Matrix(V(c)))[0] for c in T]
sol = sp.linsolve(conds, a)
(gen,) = sol
free = sorted(set().union(*[x.free_symbols for x in gen]), key=str)
assert len(free) == 2
Qs = Q.subs(dict(zip(a, gen)))
Qinf = Qs.subs({free[0]: 0, free[1]: 1})          # the member at lam = infinity
Qs = Qs.subs({free[0]: 1, free[1]: lam})          # affine parameter on the pencil
degenerate = sp.solve(sp.factor(Qs.det()), lam)
print('degenerate members of the pencil (det = 0):', degenerate, '| member at infinity degenerate:',
      Qinf.det() == 0)
primal = Qs.adjugate()                              # primal conic of the dual conic
X = sp.Matrix([m, S, D])
C_lam = sp.expand((X.T * primal * X)[0])
C0 = sp.sympify(rec['equation'].split('=')[0], locals={'m': m, 'S': S, 'D': D})
# parameter of C0 in the pencil
lam0 = sp.solve(sp.Poly(sp.expand(C_lam.subs({m: phi[0], S: phi[1], D: phi[2]})), t, u).coeffs()[0], lam)
lam0 = [x for x in lam0 if sp.expand(C_lam.subs(lam, x).subs({m: phi[0], S: phi[1], D: phi[2]})) == 0]
print('the census conic is the pencil member lam =', lam0)
special = []
for e in E:      # tangent to line e  <=>  dual conic passes through V(e)
    vals = sp.solve((sp.Matrix([V(e)]) * Qs * sp.Matrix(V(e)))[0], lam)
    vals = [v for v in vals if v not in degenerate]
    special.append({'condition': 'tangent to cell %s' % (e,), 'lam': [str(v) for v in vals],
                    'rational': all(v.is_rational for v in vals)})
pts = {}
for e, f in combinations(E, 2):     # through the crossing point of e and f
    p = sp.Matrix(V(e)).cross(sp.Matrix(V(f)))
    vals = [v for v in sp.solve(C_lam.subs({m: p[0], S: p[1], D: p[2]}), lam) if v not in degenerate]
    pts[(e, f)] = vals
    special.append({'condition': 'through crossing point of %s, %s' % (e, f), 'lam': [str(v) for v in vals],
                    'rational': all(v.is_rational for v in vals)})
both = []
for (p1, v1), (p2, v2) in combinations(pts.items(), 2):
    common = [x for x in v1 if any(sp.simplify(x - y) == 0 for y in v2)]
    if common:
        both.append({'crossing points': [str(p1), str(p2)], 'lam': [str(x) for x in common]})
print('members through two crossing points of E-lines (B = 4, genus 1):', both)
for s_ in special:
    print(s_)
inf_conds = {'tangent to %s' % (e,): (sp.Matrix([V(e)]) * Qinf * sp.Matrix(V(e)))[0] == 0 for e in E}
print('member at infinity: tangency to the E-lines:', inf_conds)
json.dump({'degenerate_members': [str(x) for x in degenerate], 'infinity_member': {k: bool(v) for k, v in inf_conds.items()},
           'T': [list(c) for c in T], 'E': [list(c) for c in E], 'quadric_lambda': [int(x) for x in lamv],
           'ruling_field_square_class': int(disc), 'c_T': int(cT), 'span_dim': int(span_dim),
           'h0_K_minus_Y': int(7 - span_dim), 'h0_Y_lower_bound': int(chi - (7 - span_dim)),
           'census_conic_lambda': [str(x) for x in lam0], 'special_members': special,
           'through_two_crossing_points': both},
          open(os.path.join(ROOT, 'exotic', 'second', 'data', 'case_7h.json'), 'w'), indent=1)
