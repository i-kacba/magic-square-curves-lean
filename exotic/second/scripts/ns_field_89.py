"""Field of definition of NS for the eight- and nine-square resolutions (PART3.md, section 3).

Same method as ns_field.py (seven squares), extended to sets B of 8 and 9 cells. NS(X~_B) (x) Q is the
sum over even T of the pieces:
  * T = {}: H and the node sums over each kept triple point (over Q);
  * node parts: T disjoint from a kept triple T_p, character of Q(sqrt prod_{d in T} l_d(p));
  * del Pezzo parts: |T| = 4 without a collinear triple, character c_T;
  * K3 parts: |T| = 6, the basis split curves of the six-line type (surfaces/picard), characters re-derived;
  * eight-line parts: |T| = 8. By surfaces/picard/NINE.md and nine/picard/ (rho(9a) = 426, refereed) the
    eight-line double planes of types 8a and 8b carry no algebraic anti-invariant class, and the one of
    type 8c carries three: the split classes of m = 0, of the circle m^2 = S^2 + D^2 and of the conic
    m^2 = S^2 - 3D^2. Their characters are re-derived here by factoring f_T on the curves.
The total rank is compared with rho = 164, 157, 150 (8a, 8b, 8c) and 426 (9a).

Run from the repository root: .venv/bin/python exotic/second/scripts/ns_field_89.py
Output: exotic/second/data/ns_field_89.json
"""
import json
import os
from itertools import combinations

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
IDX = {c: k for k, c in enumerate(CELLS)}
m, S, D, t0, t1 = sp.symbols('m S D t0 t1')
LF = [m + i * S + j * D for (i, j) in CELLS]
VEC = [(1, i, j) for (i, j) in CELLS]
RHO = {'8a': 164, '8b': 157, '8c': 150, '9a': 426}


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def ev(c, P):
    return P[0] + CELLS[c][0] * P[1] + CELLS[c][1] * P[2]


def sqf(x):
    x = sp.Rational(x)
    n = x.p * x.q
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


TRIPLES = [frozenset(t) for t in combinations(range(9), 3) if sp.Matrix([VEC[a] for a in t]).det() == 0]
MATS = [((1, 0), (0, 1)), ((-1, 0), (0, -1)), ((-1, 0), (0, 1)), ((1, 0), (0, -1)),
        ((0, 1), (1, 0)), ((0, -1), (-1, 0)), ((0, -1), (1, 0)), ((0, 1), (-1, 0))]


def act(M, cells):
    return frozenset(IDX[(M[0][0] * CELLS[c][0] + M[0][1] * CELLS[c][1],
                          M[1][0] * CELLS[c][0] + M[1][1] * CELLS[c][1])] for c in cells)


def split_class(eq, cells, point):
    """Square class of f_T on a line or conic through a rational point."""
    f = sp.sympify(eq.replace('^', '**'), locals={'m': m, 'S': S, 'D': D})
    P = sp.Poly(f, m, S, D)
    if P.total_degree() == 1:
        a, b, c = [P.coeff_monomial(v) for v in (m, S, D)]
        u, v = sp.Matrix([[a, b, c]]).nullspace()
        phi = [u[k] * t0 + v[k] * t1 for k in range(3)]
    else:
        pt = point
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        e = next(list(pair) for pair in combinations(basis, 2) if sp.Matrix([pt, pair[0], pair[1]]).rank() == 3)
        s_, u_ = sp.symbols('s_ u_')
        X = [pt[k] * s_ + (t0 * e[0][k] + t1 * e[1][k]) * u_ for k in range(3)]
        g = sp.Poly(sp.expand(f.subs({m: X[0], S: X[1], D: X[2]})), s_, u_)
        A_, B_ = g.coeff_monomial(s_ * u_), g.coeff_monomial(u_ ** 2)
        phi = [sp.expand(-B_ * pt[k] + A_ * (t0 * e[0][k] + t1 * e[1][k])) for k in range(3)]
    F = sp.Poly(sp.expand(sp.prod([LF[c].subs({m: phi[0], S: phi[1], D: phi[2]}) for c in cells])), t0, t1)
    assert not F.is_zero, eq
    const, fac = F.factor_list()
    assert all(e % 2 == 0 for _, e in fac), (eq, fac)
    return sqf(const)


# K3 characters by type (re-derived, as in ns_field.py)
lat = json.load(open(os.path.join(ROOT, 'surfaces', 'picard', 'split_lattice.json')))
sc = json.load(open(os.path.join(ROOT, 'surfaces', 'picard', 'split_curves.json')))
K3 = {}
for lab, rec in lat.items():
    cells = sc[lab]['cells']
    chars = []
    for i in rec.get('basis') or []:
        cur = next(c for c in sc[lab]['curves'] if c['eq'] == rec['curves'][i])
        pt = cur['crossing_points'][0] if cur['crossing_points'] else None
        chars.append(split_class(rec['curves'][i], cells, pt))
    K3[frozenset(cells)] = (lab, chars)


def k3_chars(T):
    for cand in {act(M, frozenset(T)) for M in MATS}:
        if cand in K3:
            return K3[cand][1]
    raise ValueError(T)


def dp_char(T):
    a, b, c, d = sorted(T)
    P, Q = cross(VEC[a], VEC[b]), cross(VEC[c], VEC[d])
    phi = {m: P[0] * t0 + Q[0] * t1, S: P[1] * t0 + Q[1] * t1, D: P[2] * t0 + Q[2] * t1}
    F = sp.Poly(sp.expand(sp.prod([LF[x].subs(phi) for x in (a, b, c, d)])), t0, t1)
    const, fac = F.factor_list()
    assert all(e % 2 == 0 for _, e in fac)
    return sqf(const)


# eight-line piece of type 8c: the eight cells other than the centre
cells8c = [c for c in range(9) if CELLS[c] != (0, 0)]
OCTIC_8C = [split_class('m', cells8c, None), split_class('m^2 - S^2 - D^2', cells8c, (1, 1, 0)),
            split_class('m^2 - S^2 + 3*D^2', cells8c, (1, 1, 0))]
print('characters of the algebraic classes of the 8c eight-line piece (m = 0, circle, conic):', OCTIC_8C)


def octic_chars(T):
    missing = [c for c in range(9) if c not in T][0]
    return OCTIC_8C if CELLS[missing] == (0, 0) else []


def span(gens):
    G = {1}
    for g in gens:
        G |= {sqf(x * g) for x in G}
    return G


cfg = json.load(open(os.path.join(ROOT, 'surfaces', 'invariants', 'configurations.json')))['configurations']
out = {}
for C in cfg:
    if C['k'] not in (8, 9):
        continue
    name = C['name']
    A = frozenset(IDX[tuple(x)] for x in C['cells'])
    trip = [t for t in TRIPLES if t <= A]
    chars = []
    for t in trip:
        p = cross(VEC[sorted(t)[0]], VEC[sorted(t)[1]])
        rest = sorted(A - t)
        for k in range(2, len(rest) + 1, 2):
            for T in combinations(rest, k):
                chars.append(('node', sqf(sp.prod([ev(d, p) for d in T]))))
    for T in combinations(sorted(A), 4):
        if not any(t <= set(T) for t in TRIPLES):
            chars.append(('dP', dp_char(T)))
    for T in combinations(sorted(A), 6):
        chars += [('K3', c) for c in k3_chars(T)]
    for T in combinations(sorted(A), 8):
        chars += [('octic', c) for c in octic_chars(T)]
    rho = 1 + len(trip) + len(chars)
    classes = sorted({c for _, c in chars})
    group = sorted(span(classes))
    mult = {c: sum(1 for _, x in chars if x == c) for c in classes}
    out[name] = {'rho_from_spanning_set': rho, 'rho_refereed': RHO[name], 'match': rho == RHO[name],
                 'characters': classes, 'multiplicities': mult, 'square_class_group': group,
                 'degree_of_field': len(group), 'rank_over_Q': 1 + len(trip) + mult.get(1, 0)}
    print(name, out[name])
json.dump({'octic_8c_characters': OCTIC_8C, 'configurations': out},
          open(os.path.join(ROOT, 'exotic', 'second', 'data', 'ns_field_89.json'), 'w'), indent=1, default=int)
