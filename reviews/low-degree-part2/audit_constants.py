"""Exact checks of the census explanations, exceptional branches and family witnesses."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod

from sympy import Matrix, Poly, cancel, factor, resultant, symbols

from audit_patterns import ROOT, CELLS, arrangement, linear, squarefree


def qclass(x):
    q = Fraction(x)
    return squarefree(q.numerator * q.denominator)


def relation_map(record):
    values = {frozenset(): 1}
    for relation in record['relations']:
        cells = frozenset(map(tuple, relation['cells']))
        values.update({group ^ cells: squarefree(value * relation['kappa'])
                       for group, value in values.items()})
    return values


def values_at_crossings(crossings, incident, classes):
    found = {1}
    for p in crossings:
        if not incident(p):
            continue
        for relation, value in classes.items():
            evaluations = [linear(c, p) for c in relation]
            if all(evaluations):
                assert squarefree(prod(evaluations)) == value
                found.add(value)
    return found


def generic_conic_point(M, seed):
    P = Matrix([Fraction(a) for a in seed])
    unit = Matrix.eye(3)
    indices = [i for i in range(3) if i != next(j for j in range(3) if P[j])]
    for t in range(20):
        R = unit[:, indices[0]] + t * unit[:, indices[1]]
        Q = (R.T * M * R)[0] * P - 2 * (P.T * M * R)[0] * R
        if all(linear(c, Q) != 0 for c in CELLS):
            assert (Q.T * M * Q)[0] == 0
            return Q
    raise AssertionError('no point off the nine cell lines')


def census_constants():
    crossing = arrangement()
    source = ROOT / 'search/low-degree'
    lines = json.loads((source / 'census_lines.json').read_text())['records']
    conics = json.loads((source / 'census_conics.json').read_text())['records']
    line_checks = Counter()
    for row in lines:
        if row['k'] < 7:
            continue
        classes = relation_map(row)
        coefficients = row['curve']['equation']
        found = values_at_crossings(crossing, lambda p: sum(a * b for a, b in zip(coefficients, p)) == 0, classes)
        group = {1}
        for k in found:
            group |= {squarefree(v * k) for v in group}
        if group != set(classes.values()):
            print('Line group only partly explained:', coefficients, row['cells'], group, set(classes.values()))
        line_checks['records'] += 1
        line_checks['full_group'] += group == set(classes.values())
        line_checks['nontrivial_found'] += len(found) > 1
    assert line_checks['records'] == 65
    print('Line checks:', line_checks, flush=True)

    conic_checks = Counter()
    points = {}
    for row in conics:
        curve = row['curve']
        if 'k' not in row:
            continue
        key = tuple(curve['matrix'])
        cells = set(map(tuple, row['cells']))
        classes = relation_map(row)
        if key not in points:
            M = Matrix(3, 3, [Fraction(x) for x in key])
            points[key] = (M, M.adjugate(), generic_conic_point(M, curve['rational_point']))
        M, dual, sample = points[key]
        tangents = [c for c in sorted(cells) if (Matrix((1, *c)).T * dual * Matrix((1, *c)))[0] == 0]
        assert set(tangents) == cells & set(map(tuple, curve['tangent_cells']))
        found = {1}
        for c, d in combinations(tangents, 2):
            value = qclass(2 * (Matrix((1, *c)).T * dual * Matrix((1, *d)))[0])
            assert value == qclass(linear(c, sample) * linear(d, sample)) == classes[frozenset((c, d))]
            found.add(value)
            conic_checks['pairs'] += 1
        if row['k'] < 7:
            continue
        by_F = values_at_crossings(crossing, lambda p: (Matrix(p).T * M * Matrix(p))[0] == 0, classes)
        group = {1}
        for k in found:
            group |= {squarefree(v * k) for v in group}
        conic_checks['records'] += 1
        conic_checks['nontrivial_T'] += len(found) > 1
        conic_checks['nontrivial_F'] += len(by_F) > 1
        conic_checks['full_group_T'] += group == set(classes.values())
        for k in by_F:
            group |= {squarefree(v * k) for v in group}
        conic_checks['full_group_T_and_F'] += group == set(classes.values())
        if group != set(classes.values()):
            print('Conic group only partly explained:', curve['equation'], row['complement'],
                  sorted(group), sorted(set(classes.values())))
    assert conic_checks['pairs'] == 1593 and conic_checks['records'] == 38
    print('Conic checks:', conic_checks, flush=True)


def higher_curves():
    m, S, D, t = symbols('m S D t')
    phi = (m*m + 4*m*S - 3*S*S - D*D)**2 - 8*S*S*((m-S)**2 - D*D)
    H = D*D + 4*(S-m)*D - S*S + 3*m*m
    fourth = [(-1, 0), (-1, -1), (0, -1), (1, -1)]
    assert Poly(H*H - 8*prod(linear(c, (m, S, D)) for c in fourth) - phi, m, S, D).is_zero
    assert prod(linear(c, (1, 0, -1)) for c in fourth) == 8
    R = (t*t+1)**2 / (4*t*(t*t-1))
    quartic = (t, t+R, 1)
    quintic = (1/R, 1/R-t, 1)
    assert cancel(linear((-1, -1), quartic) * linear((1, 0), quartic) +
                  ((t*t + 2*t - 1)*(3*t*t - 1) / (4*t*(t*t-1)))**2) == 0
    assert cancel(linear((0, -1), quintic) * linear((0, 1), quintic) +
                  ((t**4 - 6*t*t + 1)/(t*t+1)**2)**2) == 0
    assert linear((-1, -1), (0, 1, 0)) * linear((1, 0), (0, 1, 0)) == -1
    assert linear((0, -1), (0, 0, 1)) * linear((0, 1), (0, 0, 1)) == -1
    print('Fourth relation of Phi and the two quotient relations checked exactly.')


def quadratic_conic_intersections():
    data = json.loads((ROOT / 'search/low-degree/quadratic_conics_relative.json').read_text())
    orbits = data['joint_orbits']
    raw = data['raw_records']
    assert len(orbits) == 14 and len(raw) == 150
    assert sum(row['k'] == 7 and row['relative_kappa_trivial'] for row in raw) == 32
    S, D = symbols('S D')
    p = Matrix([1, S, D])
    intersections = Counter()
    for row in orbits:
        parts = [Matrix(3, 3, [Fraction(x[i]) for x in row['matrix_exact']]) for i in range(2)]
        a, b = [(p.T * M * p)[0] for M in parts]
        res = Poly(resultant(a, b, D), S)
        assert not res.is_zero, row
        for s in res.ground_roots():
            gcd = Poly(a.subs(S, s), D).gcd(Poly(b.subs(S, s), D))
            assert not gcd.is_zero, row
            for d in gcd.ground_roots():
                values = {c: linear(c, (1, s, d)) for c in CELLS}
                intersections['chart_points'] += 1
                if 0 not in values.values() and len(set(values.values())) == 9:
                    intersections['nondegenerate'] += 1
                    kept = {qclass(values[tuple(c)]) for c in row['cells']}
                    intersections['nondegenerate_lifts'] += len(kept) == 1
                    print('Nondegenerate quadratic-conic intersection:', row['config'], row['d'], (1, s, d), kept)
    print('Quadratic conic rational intersections (counted by orbit in m=1):', intersections)


def local_examples():
    t, u, v = symbols('t u v')
    # A rational nodal cubic through the known Bremner–Sallows board.
    m, S, D = 425**2, -425**2 + Fraction(373**2, 2)*t*t, 138600 + t*(t*t - 2)
    assert Poly(m*(m+S) - 2*(Fraction(425*373, 2)*t)**2, t).is_zero
    assert Poly(S + 41496, t).rem(Poly(t*t-2, t)).is_zero
    assert Poly(D - 138600, t).rem(Poly(t*t-2, t)).is_zero
    values = tuple(linear(c, (m, -41496, 138600)) for c in CELLS)
    assert len(set(values)) == 9 and all(values) and sum(squarefree(a) == 1 for a in values) == 7
    # A degree-two constant with arbitrarily large prime support at bad reduction.
    p = symbols('p')
    point = (u*u, p*v*v-u*u, u*v)
    assert Poly(linear((0, 0), point)*linear((1, 0), point) - p*(u*v)**2, u, v).is_zero
    print('Local domain witness and degree-bound bad-reduction example checked.')


LAYOUT = ((1, 0), (-1, -1), (0, 1), (-1, 1), (0, 0), (1, -1), (0, -1), (1, 1), (-1, 0))


def board(p, released, expected, group):
    cells = tuple(linear(c, p) for c in LAYOUT)
    indices = ((0, 1, 2), (3, 4, 5), (6, 7, 8), (0, 3, 6), (1, 4, 7), (2, 5, 8), (0, 4, 8), (2, 4, 6))
    assert cells == expected and len(set(cells)) == 9 and all(cells)
    assert {sum(cells[i] for i in row) for row in indices} == {3 * p[0]}
    classes = {c: squarefree(v) for c, v in zip(LAYOUT, cells) if c not in released}
    assert all(v in group for v in classes.values())
    return tuple(classes.values())


def family_witnesses():
    t, u = symbols('t u')
    p = (12, 24, -13)
    assert 2 * p[0] == p[1]
    entries = (36, 1, -1, -25, 12, 49, 25, 23, -12)
    G = {-3, -1, 1, 3}
    for name, exclude in [('7b', {(0, 1), (1, 1)}), ('8b', {(1, 1)})]:
        print(name, board(p, exclude, entries, G))
    f = prod(linear(c, (1, 2, t)) for c in [(-1, -1), (-1, 0), (-1, 1), (1, -1)])
    at = Fraction(-13, 12)
    assert 3 * f.subs(t, at) == Fraction(35, 24)**2
    assert Poly(27 * f.subs(t, (3-u)/3) - (u**3 - 36*u), u).is_zero
    X, Y = Fraction(25, 4), Fraction(-35, 8)
    assert Y*Y == X**3 - 36*X and X.denominator != 1

    p = (5, 3, -1)
    assert p[0] == 2*p[1] + p[2]
    print('7h', board(p, {(0, 0), (1, 1)}, (8, 3, 4, 1, 5, 9, 6, 7, 2), {1, 2, 3, 6}))
    f = prod(linear(c, (2+t, 1, t)) for c in [(-1, -1), (-1, 0), (-1, 1), (1, 0)])
    assert 3 * f.subs(t, Fraction(-1, 3)) == Fraction(4, 3)**2
    assert factor(108 * f.subs(t, u/6)) == (u+6)*(u+3)*(u+18)
    X, Y = Fraction(-2), Fraction(8)
    assert Y*Y == (X+6)*(X+3)*(X+18)
    slope = (3*X*X + 54*X + 180)/(2*Y)
    assert slope*slope - 27 - 2*X == Fraction(73, 16)
    print('Positive rank witnesses: x = 25/4 on the first twist, x(2P) = 73/16 on the Lo Shu twist.')


if __name__ == '__main__':
    census_constants()
    higher_curves()
    quadratic_conic_intersections()
    local_examples()
    family_witnesses()
