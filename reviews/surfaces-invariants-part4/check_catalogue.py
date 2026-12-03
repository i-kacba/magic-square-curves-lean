"""Exact twelve-row catalogue sample and relative fields of the three 7g conics."""
import ast
import json
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations
from math import gcd, isqrt
from operator import xor
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'surfaces/invariants'
M, S, D = sp.symbols('m S D')
XYZ = sp.Matrix((M, S, D))
INDICES = (0, 3, 8, 55, 74, 90, 94, 95, 97, 104, 125, 129)


def zero(a):
    return sp.expand(a) == 0


def form(cell):
    return sp.Matrix((1, *cell))


def primitive(v):
    values = tuple(map(int, v))
    g = gcd(*values)
    sign = 1 if next(x for x in values if x) > 0 else -1
    return tuple(sign*x//g for x in values)


def span(vectors):
    result = {0}
    for item in vectors:
        result |= {a ^ item for a in result}
    return result


def restricted(poly, row):
    a, b = sp.symbols('a b')
    p, q = row.T.nullspace()
    expression = poly.subs(dict(zip(XYZ, a*p+b*q)), simultaneous=True)
    return sp.Poly(expression, a, b), p, q


def root_loci(poly, conic, cells):
    rows = list(map(form, cells))
    singular_points = {primitive(a.cross(b)) for a,b in combinations(rows, 2)}
    hits = []
    for point in sorted(singular_points):
        subs = dict(zip(XYZ, point))
        if not zero(poly.subs(subs, simultaneous=True)):
            continue
        gradient = sp.Matrix([sp.diff(poly, x).subs(subs, simultaneous=True) for x in XYZ])
        assert any(not zero(z) for z in gradient)
        hits.append({i: 2 if conic and all(zero(z) for z in row.cross(gradient)) else 1
                     for i, row in enumerate(rows) if row.dot(point) == 0})
    candidate_tangencies = {}
    for i, row in enumerate(rows):
        k = 1
        if conic:
            restriction, p, q = restricted(poly, row)
            a, b = restriction.gens
            aa, bb, cc = [restriction.coeff_monomial(mon) for mon in (a*a, a*b, b*b)]
            if zero(bb*bb-4*aa*cc):
                k = 2
                point = q if zero(aa) else -bb*p+2*aa*q
                assert any(not zero(z) for z in point)
                candidate_tangencies[i] = point
        multiplicities = [hit[i] for hit in hits if i in hit]
        assert (len(multiplicities) <= 1 if k == 2 else all(x == 1 for x in multiplicities))
        uncovered = (2 if conic else 1) - sum(multiplicities)
        assert uncovered >= 0 and uncovered % k == 0
        hits.extend([{i: k} for _ in range(uncovered//k)])
    return hits, candidate_tangencies


def smooth_lift_data(poly, degree, cells):
    loci, tangent_points = root_loci(poly, degree == 2, cells)
    a = (1 << len(cells)) - 1

    def mod_sign(bits):
        return min(bits, a ^ bits)

    inertias = [mod_sign(sum(1 << i for i,v in point.items() if v % 2)) for point in loci]
    group = span(inertias)
    size = len(group)
    node_incidence = node_curves = delta = 0
    for contact, inertia in zip(loci, inertias):
        branches = size//(2 if inertia else 1)
        if len(contact) == 3:
            vanishing = span(mod_sign(1 << i) for i in contact)
            node_curves += size//len(group & vanishing)
            node_incidence += branches
            double = [i for i in contact if contact[i] == 2]
            if double and mod_sign(1 << double[0]) in group:
                delta += branches//2
        else:
            vanishing = span(mod_sign(1 << i) for i in contact)
            per_image = len(group & vanishing)//(2 if inertia else 1)
            assert per_image in (1, 2)
            if per_image == 2:
                delta += branches//2 * max(contact.values()) if len(contact) == 2 else branches//2
    genus = 1-size + sum(size//2 for x in inertias if x)//2
    k = size*degree//2
    result = (genus, k, 2*genus-2+2*delta-k, delta, node_incidence, node_curves, 64//size)
    return result, group, tangent_points


def field_setup(record):
    source = record['curve']
    if 'matrix ' not in source:
        return sp.sympify(source.split('=')[0], locals={'m': M, 'S': S, 'D': D}), None
    d = int(record['field'].split('sqrt ')[1][:-1])
    z = sp.sqrt(d)
    matrix = sp.Matrix(3, 3, [sp.Rational(a)+sp.Rational(b)*z for a,b in ast.literal_eval(source.split('matrix ')[1])])
    assert matrix.det().expand() != 0
    return sp.expand((XYZ.T*matrix*XYZ)[0]), d


def rational_square(q):
    q = Fraction(q)
    return q >= 0 and isqrt(q.numerator)**2 == q.numerator and isqrt(q.denominator)**2 == q.denominator


def coefficients(q, d):
    r = sp.sqrt(d)
    q = sp.expand(q)
    b = sp.simplify(q.coeff(r))
    a = sp.simplify(q-b*r)
    return Fraction(a), Fraction(b)


def quadratic_square(a, b, d):
    if b == 0:
        return rational_square(a) or rational_square(a/d)
    norm = a*a-d*b*b
    if not rational_square(norm):
        return False
    sq = Fraction(isqrt(norm.numerator), isqrt(norm.denominator))
    return any(x > 0 and rational_square(x) for x in ((a+sq)/2, (a-sq)/2))


def check_relative_field(poly, d, cells, group, tangencies):
    assert tangencies
    point = next(iter(tangencies.values()))
    grad_p = sp.Matrix([sp.diff(poly, x) for x in XYZ])
    mat = sp.hessian(poly, XYZ)/2
    pivot = next(i for i, entry in enumerate(point) if not zero(entry))
    axes = [sp.eye(3).col(i) for i in range(3) if i != pivot]
    for n in range(16):
        q = axes[0]+n*axes[1]
        sec = (q.T*mat*q)[0]*point - grad_p.subs(dict(zip(XYZ, point)), simultaneous=True).dot(q)*q
        values = [sp.expand(form(c).dot(sec)) for c in cells]
        if all(values):
            assert zero(poly.subs(dict(zip(XYZ, sec)), simultaneous=True))
            break
    else:
        raise AssertionError('could not choose a value point off the arrangement')
    ks = []
    for mask in range(1, 128):
        if mask.bit_count() % 2 or any((mask & g).bit_count() % 2 for g in group):
            continue
        a, b = coefficients(sp.prod(v for i,v in enumerate(values) if mask & (1 << i)), d)
        matches = [z for z in (1,-1,2,-2,3,-3,6,-6) if quadratic_square(a*z, b*z, d)]
        assert matches, (d, a, b)
        ks.append(matches[0])
    assert len(ks) == 7
    assert set(ks) == ({-2, -1, 1, 2} if d == 3 else {-1, 1})
    print(f'7g over Q(sqrt({d})): representatives of relative relation classes {sorted(set(ks))}')


def branch_line(record, cells):
    line = sp.Matrix([sp.diff(field_setup(record)[0], x) for x in XYZ])
    forms = [form(c) for c in cells]
    assert line in forms
    active = [f for f in forms if f != line]
    groups = {}
    for a in active:
        groups.setdefault(primitive(a.cross(line)), []).append(a)
    points = len(groups)
    size = 2**(points-1)
    genus = 1-size + points*size//4
    nodes = size//2 * sum(len(xs) == 2 for xs in groups.values())
    result = (genus, size//2, 2*genus-2-size//2, 0, nodes, nodes, 32//size)
    if record['configuration'] == '7f':
        assert all(len(forms) == 2 and forms[0] + forms[1] == 2*line for forms in groups.values())
        print('7f centre line: opposing restrictions have ratio -1; component field Q(i)')
    return result


def quartic_7d():
    x = sp.symbols('x')
    den = 4*x*(x*x-1)
    num = (x*x+1)**2
    front = [den*(x+j) for j in (-1, 0, 1)]
    back = [x*x-2*j*x+1-2*j*j for j in (-1, 0, 1)]
    last = 3*x*x-1
    assert all(zero(-num+j*den+b*b) for j,b in zip((-1, 0, 1), back))
    assert zero(2*x*den+num-last*last)
    assert sp.prod(front).expand() == (den**4/4).expand()
    node_labels = set()
    for value in (-1, 0, 1):
        assert sorted(next(i for i in range(3) if sp.diff(f, x, i).subs(x, value) != 0) for f in front) == [1, 1, 2]
        assert last.subs(x, value) != 0
        node_labels.add(tuple(f.subs(x, value)/last.subs(x, value) for f in back))
    assert len(node_labels) == 3
    assert sp.LC(sp.Poly(num+x*den, x)) == 5 and sp.LC(sp.Poly(x*den, x)) == 4
    # Inertia is generated by the three different pairs of front signs.
    assert len(span((3, 5, 6))) == 4
    return (0, 8, -10, 0, 6, 3, 16)



def campedelli_stabilizer_example(cells, stabilizer):
    rows = list(map(form, cells))
    triple_indices = [trip for trip in combinations(range(7), 3) if not sp.Matrix.hstack(*(rows[i] for i in trip)).det()]
    for perm in permutations(range(1, 8)):
        if any(reduce(xor, (perm[i] for i in triple)) == 0 for triple in triple_indices):
            continue
        common = [mask for mask in stabilizer if mask and not reduce(xor, (perm[i] for i in range(7) if mask & (1 << i)), 0)]
        if common:
            print('7h genus-one sample has a nontrivial stabilizer in a free group:', perm, common)
            return
    raise AssertionError('no free subgroup stabilizes the sample component')


def main():
    configs = {a['name']: list(map(tuple,a['cells'])) for a in json.loads((DATA / 'configurations.json').read_text())['configurations']}
    rows = json.loads((DATA / 'curve_catalogue.json').read_text())['curves']
    assert len(rows) == 130
    for i in INDICES:
        row = rows[i]
        if row['source'] == 'census':
            cells = list(map(tuple, row['cells']))
            poly, field_d = field_setup(row)
            result, group, tangent_points = smooth_lift_data(poly, row['plane_degree'], cells)
            if i == 90:
                campedelli_stabilizer_example(cells, group)
            if field_d is not None:
                check_relative_field(poly, field_d, cells, group, tangent_points)
        elif row['source'].startswith('lines.json'):
            result = branch_line(row, configs[row['configuration']])
        else:
            assert i == 129
            result = quartic_7d()
        keys = ('genus', 'K.Y', 'Y^2', 'delta', 'node_incidence', 'node_curves_met', 'components')
        for key, value in zip(keys, result):
            assert row[key] == value or (row[key] is None and key in ('node_incidence', 'node_curves_met')), (i, key, value, row)
        print(i, row['configuration'], result)
    omissions = sum(row['node_incidence'] is None for row in rows)
    assert omissions in (0, 25)
    print(f'{len(INDICES)} spot checks on eight configurations; {omissions} unfilled node-incidence fields')


if __name__ == '__main__':
    main()
