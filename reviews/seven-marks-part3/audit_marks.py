"""Exact incidence, step-class and equation checks for marks part 3."""

import json
import re
from collections import Counter
from itertools import combinations, product
from math import gcd
from pathlib import Path

from sympy import Poly, Rational, expand, factor_list, gcd as poly_gcd, sqrt, symbols, sympify


ROOT = Path(__file__).resolve().parents[2]
m, S, D, t = symbols('m S D t')
CELLS = tuple(product(range(-1, 2), repeat=2))
LINES = {f'row{i}': ([(i, j) for j in range(-1, 2)], (1, i, 0), (0, 0, 1))
         for i in range(-1, 2)}
LINES.update({f'col{j}': ([(i, j) for i in range(-1, 2)], (1, 0, j), (0, 1, 0))
              for j in range(-1, 2)})
LINES.update({'diag+': ([(i, i) for i in range(-1, 2)], (1, 0, 0), (0, 1, 1)),
              'diag-': ([(i, -i) for i in range(-1, 2)], (1, 0, 0), (0, 1, -1))})
COINC = (S, D, S-D, S+D, S-2*D, S+2*D, 2*S-D, 2*S+D)
R = (t*t+1)**2
H = 4*t*(t*t-1)


def load(name):
    return json.loads((ROOT / name).read_text())


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    return tuple(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))


def value(c, point):
    return dot((1, *c), point)


def equation(text):
    return sympify(text.split('=')[0].replace('^', '**'), locals={'m': m, 'S': S, 'D': D})


def square_class(c):
    c = Rational(c)
    n = abs(int(c.p*c.q))
    p = 2
    while p*p <= n:
        while n % (p*p) == 0:
            n //= p*p
        p += 1
    return n if c > 0 else -n


def census():
    rows = [r for r in load('search/low-degree/census.json')['records'] if r['k'] >= 7]
    rational = [r for r in rows if r['curve_field'] == 'Q']
    quadratic = [r for r in rows if r['curve_field'] != 'Q']
    hits = Counter()
    for row in rational:
        F = equation(row['equation'])
        if F.subs({m: 1, S: 0, D: 0}):
            continue
        assert row['curve_type'] == 'line' and row['degenerate']
        hits[expand(F)] += 1
    assert len(rational) == 104 and sum(hits.values()) == 25 and set(hits) == {D, S-D}
    assert len(quadratic) == 14
    assert all(r['conic_matrix_exact'][0] == ['1', '0'] for r in quadratic)
    print('104 rational and 14 quadratic records. P0 incidence:', dict(hits))


def primitive(pair):
    div = gcd(*pair) * (1 if next(a for a in pair if a) > 0 else -1)
    return tuple(a//div for a in pair)


def line_check(rows):
    exceptional = {primitive((c[1]-d[1], d[0]-c[0])) for c, d in combinations(CELLS, 2)}
    assert len(exceptional) == 8 and (3, 1) not in exceptional
    counts = Counter()
    for name, cells in rows.items():
        for a, b in exceptional | {(3, 1)}:
            slopes = {i*a+j*b for i, j in cells}
            count = len(slopes)
            rank = count-1
            genus = 1+Rational(2**rank, 4)*(count-4)
            if (a, b) == (3, 1):
                assert genus == {7: 49, 8: 129, 9: 321}[len(cells)]
            else:
                counts[len(cells), genus] += 1
    print('Coincidence directions by k and genus:', sorted(counts.items()))


def pair_check(configurations):
    x, y = symbols('x y')
    branch = ((0, 1), (1, 1), (-1, 1), (1, 0))
    orbit_counts = {}
    for name, cells in configurations.items():
        if len(cells) != 7:
            continue
        complete = [name for name, (ls, _, _) in LINES.items() if set(ls) <= cells]
        pairs = []
        for a, b in combinations(complete, 2):
            L1, M1, step1 = LINES[a]
            L2, M2, step2 = LINES[b]
            common = set(L1) & set(L2)
            if not common:
                continue
            (c0,) = common
            P = cross(tuple(u-x*v for u, v in zip(M1, step1)), tuple(u-y*v for u, v in zip(M2, step2)))
            shared = Poly(value(c0, P), x, y)
            assert expand(shared.as_expr() - shared.coeff_monomial(x*y)*(x+L1.index(c0)-1)*(y+L2.index(c0)-1)) == 0
            assert shared.coeff_monomial(x*y)
            residual = [Poly(value(c, P), x, y) for c in sorted(cells - set(L1) - set(L2))]
            assert len(residual) == 2
            usable = []
            for f in residual:
                axy, bx, cy, c = [f.coeff_monomial(k) for k in (x*y, x, y, 1)]
                if axy*c != bx*cy:
                    count = sum(axy*u*v + bx*u*w + cy*v*z + c*z*w == 0
                                for (u, z), (v, w) in product(branch, repeat=2))
                    usable.append(count)
            assert usable
            pairs.append(frozenset((frozenset(L1), frozenset(L2))))
        remaining = set(pairs)
        count = 0
        while remaining:
            pair = remaining.pop()
            count += 1
            for swap, a, b in product((False, True), (-1, 1), (-1, 1)):
                def action(c):
                    i, j = c[::-1] if swap else c
                    return a*i, b*j

                if {action(c) for c in cells} == cells:
                    remaining.discard(frozenset(frozenset(map(action, L)) for L in pair))
        orbit_counts[name] = count
    assert orbit_counts == dict(zip((f'7{c}' for c in 'abcdefgh'), (4, 5, 4, 2, 3, 2, 1, 1)))
    print('Intersecting pair orbits:', orbit_counts)


def records():
    expected = {
        '7a': {m*m+S*S-D*D}, '7b': {m*m+m*S-S*D+D*D},
        '7c': {2*m+S+D, 3*m+S+D, m+S+3*D}, '7d': {2*m+S},
        '7e': {m+S-2*D}, '7f': set(), '7g': {m*m-S*S-D*D}, '7h': {m*m-S*S-D*D},
    }
    for name, equations in expected.items():
        log = (ROOT / f'seven/marks/out/pairs_{name}.out').read_text()
        assert 'no plane relation' not in log and 'plane curve not defined over Q' not in log
        actual = set()
        for eq, coefficient in re.findall(r'\]: (.*) = 0; F\(1,0,0\) = (-?\d+)', log):
            F = equation(eq)
            assert F.subs({m: 1, S: 0, D: 0}) == int(coefficient) and int(coefficient) % 8
            actual.add(F)
        assert actual == equations, (name, actual)
    log = (ROOT / 'seven/marks/out/classify_7b.out').read_text()
    canonical = set()
    for eq, coefficient in re.findall(r'\]: (.*) = 0 over Q; F\(1,0,0\) = (-?\d+)', log):
        F = equation(eq.replace('mm', 'm').replace('SS', 'S').replace('DD', 'D')).subs(D, -D)
        assert F.subs({m: 1, S: 0, D: 0}) == int(coefficient) and int(coefficient) % 8
        canonical.add(F if int(coefficient) > 0 else -F)
    assert canonical == {2*m+D, m+S-3*D, m*m+m*S-S*D+D*D}
    gamma = D**4+4*D**2*S*m-2*D**2*m**2-4*S*m**3+5*m**4
    quintic = m*((m+S)**2+D**2)**2-4*(m+S)*((m+S)**2-D**2)*D**2
    phi = (m*m+4*m*S-3*S*S-D*D)**2-8*S*S*((m-S)**2-D*D)
    assert [F.subs({m: 1, S: 0, D: 0}) for F in (phi, gamma, quintic)] == [1, 5, 1]
    print('All intersecting-pair output equations and the three higher-degree coefficients verified.')


def factor_data(f, d):
    scalar, factors = factor_list(f, t)
    odd = set()
    for g, exp in factors:
        poly = Poly(g, t)
        scalar *= poly.LC()**exp
        if exp % 2:
            odd.add(poly.monic().as_expr())
    if (d-Poly(f, t).degree()) % 2:
        odd.add(None)
    return frozenset(odd), square_class(scalar)


def lift_status(param, cells):
    assert poly_gcd(poly_gcd(param[0], param[1]), param[2]) == 1
    d = max(Poly(p, t).degree() for p in param)
    A = sorted(cells)
    f0 = value(A[0], param)
    relations = {frozenset(): {1}}
    for c in A[1:]:
        support, scalar = factor_data(f0*value(c, param), 2*d)
        for old, classes in [(old, set(classes)) for old, classes in relations.items()]:
            relations.setdefault(old ^ support, set()).update(square_class(scalar*k) for k in classes)
    support = frozenset().union(*relations)
    B = sum(1 if g is None else Poly(g, t).degree() for g in support)
    rank = len(relations).bit_length()-1
    genus = 1+Rational(2**rank, 4)*(B-4)
    constant = {name for name, (line, _, step) in LINES.items() if set(line) <= cells and
                (g := expand(dot(step, param))) and factor_data(g*f0, 2*d)[0] in relations}
    return genus, B, rank, constant, relations[frozenset()]


def curve_checks(configurations):
    special = [
        ('7c', '3m+S+D', (t, -3*t-1, 1), {'diag+'}),
        ('7d', '2m+S', (t, -2*t, 1), {'col0'}),
        ('7d', 'Gamma', (t*H, -t*H-R, H), set()),
    ]
    for name, label, param, expected in special:
        g, b, r, classes, field = lift_status(param, configurations[name])
        assert (g, b, r, classes) == (0, 3, 2, expected), (name, label, g, b, r, classes)
        assert field != {1}
        print(name, label, 'rational geometric components;', 'constant marks', classes, 'square-class group', field)
    circle = (t*t+1, 2*t, t*t-1)
    curves = [
        ('7a', (t*t-1, 2*t, t*t+1), {'col-1', 'col1', 'diag+', 'diag-'}),
        ('7b', (1, t, -2), {'row0', 'row1'}),
        ('7b', (t, 3-t, 1), {'row0', 'row1'}),
        ('7b', (t-1, t*t+1, t+1), {'row0', 'row1', 'diag-'}),
        ('7c', (t, -2*t-1, 1), {'diag+', 'diag-'}),
        ('7c', (t, -t-3, 1), {'row1', 'diag+'}),
        ('7d', (1, t, -2), {'row0', 'row1'}),
        ('7d', (1, t, 2), {'row0', 'row1'}),
        ('7d', (t, -t-2, 1), {'row0', 'row1'}),
        ('7d', (t, 2-t, 1), {'row0', 'row1'}),
        ('7d', (H, t*R-H, R), {'row0', 'row1'}),
        ('7e', (t, 2-t, 1), {'row1', 'diag-'}),
        ('7g', circle, {'row1', 'col-1', 'col1'}),
        ('7g', (t, 1, t+2), {'col-1', 'col1'}),
        ('7g', (t, 1, -t-2), {'col-1', 'col1'}),
        ('7g', (t, 1, t+3), {'col-1', 'col1'}),
        ('7g', (t, 1, -t-3), {'col-1', 'col1'}),
        ('7h', circle, {'row1', 'col1'}),
    ]
    for name, param, steps in curves:
        g, _, _, classes, field = lift_status(param, configurations[name])
        assert g == 1 and steps <= classes and field != {1}, (name, param, g, classes, field)
    print('All 18 rational-base genus-one cases have the asserted constant marks.')


def witnesses():
    param = (1, t*t/2-1, t*(t*t-2))
    assert expand(param[2]**2 - 8*param[1]**2*(1+param[1])) == 0
    assert expand(value((1, 0), param) - 2*(t/2)**2) == 0
    assert Poly(param[1], t).gcd(Poly(param[2], t)).monic().as_expr() == t*t-2
    X, Y = Rational(25, 4), Rational(-35, 8)
    assert Y**2 == X**3-36*X and X.q != 1
    double_x = (3*X*X-36)**2/(2*Y)**2-2*X
    assert all(sqrt(double_x+offset).is_Rational for offset in (-6, 0, 6))
    print('Nonsplit branch at P0 and positive-rank degenerate Corollary 2 control checked.')


def main():
    configurations = {r['name']: set(map(tuple, r['cells'])) for r in
                      load('surfaces/invariants/configurations.json')['configurations'] if r['k'] >= 7}
    census()
    line_check(configurations)
    pair_check(configurations)
    records()
    curve_checks(configurations)
    witnesses()


if __name__ == '__main__':
    main()
