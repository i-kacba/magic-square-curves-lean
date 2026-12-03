"""Recount all span orbits and match all catalogue records to independent data."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json

import sympy as sp

from audit_charts import GRID, LS, ROOT, arrangement_lines, configs, cross, dot, form, primitive, zero_groups

M, S, D = sp.symbols('m S D')
XYZ = sp.Matrix((M, S, D))
MONOMIALS = (M**2, S**2, D**2, M*S, M*D, S*D)
SYMMETRIES = list(product((False, True), (-1, 1), (-1, 1)))


def transform(p, symmetry):
    swap, a, b = symmetry
    x, y = p[::-1] if swap else p
    return a*x, b*y


def polynomial_key(cells, polynomial):
    poly = sp.Poly(polynomial, *XYZ)
    degree = poly.total_degree()
    monomials = (M, S, D) if degree == 1 else MONOMIALS
    original = [Fraction(poly.coeff_monomial(mon)) for mon in monomials]
    denominator = sp.ilcm(*[v.denominator for v in original])
    coeff = [int(x*denominator) for x in original]
    keys = []
    for symmetry in SYMMETRIES:
        swap, a, b = symmetry
        new_cells = sorted(transform(c, symmetry) for c in cells)
        if degree == 1:
            m, s, d = coeff
            x, y = transform((s, d), symmetry)
            new = (m, x, y)
        else:
            mm, ss, dd, ms, md, sd = coeff
            first, second = (dd, ss) if swap else (ss, dd)
            x, y = transform((ms, md), symmetry)
            new = (mm, first, second, x, y, a*b*sd)
        keys.append((tuple(new_cells), primitive(new)))
    return min(keys)


def square_class(q):
    v = Fraction(q)
    assert v
    result = -1 if v < 0 else 1
    for prime, exponent in sp.factorint(abs(v.numerator)*v.denominator).items():
        if exponent % 2:
            result *= int(prime)
    return result


def square_group(values):
    group = {1}
    for val in values:
        group |= {square_class(val*known) for known in group}
    return frozenset(group)


def line_field(line, groups):
    p, q = (cross(line, e) for e in ((1, 0, 0), (0, 1, 0)))
    if not any(cross(p, q)):
        p, q = (cross(line, e) for e in ((1, 0, 0), (0, 0, 1)))
        if not any(cross(p, q)):
            p, q = (cross(line, e) for e in ((0, 1, 0), (0, 0, 1)))
    assert any(cross(p, q))
    vals = []
    for group in groups:
        l = form(group[0])
        w = p if dot(l, p) else q
        vals.extend(Fraction(dot(form(c), w), dot(l, w)) for c in group[1:])
    return square_group(vals)


def dual_candidates():
    result = {}
    triples = [T for T in combinations(GRID, 3) if not dot(form(T[0]), cross(form(T[1]), form(T[2])))]
    six_sets = {frozenset(A) for A in combinations(GRID, 6) if not any(set(T) <= set(A) for T in triples)}
    assert six_sets == {frozenset((i, j) for i, j in GRID if i != sign*j) for sign in (-1, 1)}
    assert all(any(set(T) <= set(A) for T in triples) for A in combinations(GRID, 7))
    for five in combinations(GRID, 5):
        if any(set(T) <= set(five) for T in triples):
            continue
        [coeff] = sp.Matrix([[1, i*i, j*j, 2*i, 2*j, 2*i*j] for i, j in five]).nullspace()
        a, b, c, d, e, f = coeff
        dual = sp.Matrix([[a, d, e], [d, b, f], [e, f, c]])
        assert dual.det() != 0
        primal = dual.adjugate()
        polynomial = (XYZ.T * primal * XYZ)[0].expand()
        tangent = frozenset(c for c in GRID if (sp.Matrix(form(c)).T * dual * sp.Matrix(form(c)))[0] == 0)
        result[tangent] = (dual, primal, polynomial)
    return result


def conic_field(dual, primal, tangent, cells):
    point = dual * sp.Matrix(form(tangent[0]))
    pivot = next(i for i, component in enumerate(point) if component)
    rows = [sp.eye(3).col(i) for i in range(3) if i != pivot]
    for j in range(len(cells)*2 + 1):
        chord = rows[0] + j*rows[1]
        p = (chord.T*primal*chord)[0]*point - 2*(point.T*primal*chord)[0]*chord
        vals = [dot(form(c), p) for c in tangent]
        if all(vals):
            assert (p.T*primal*p)[0] == 0
            return square_group([v/vals[0] for v in vals[1:]])
    raise AssertionError('No rational point away from the tangent lines')


def independent_catalogue():
    census = {}
    lines = arrangement_lines()
    candidates = dual_candidates()
    zero_or_equal = {form(c) for c in GRID} | {primitive((0, a[0]-b[0], a[1]-b[1]))
                                                for a, b in combinations(GRID, 2)}
    for name, cells in configs().items():
        for line in lines:
            groups, omitted = zero_groups(cells, line)
            n = len(groups)
            if n not in (3, 4):
                continue
            field = line_field(line, groups)
            components = 2**(len(cells) - len(omitted) - n)
            key = polynomial_key(cells, dot(line, XYZ))
            census[key] = (name, 1, n - 3, 2**(n - 1), components, field, bool(omitted), line in zero_or_equal)
        for full_tangent, (dual, primal, eq) in candidates.items():
            tangent = sorted(full_tangent.intersection(cells))
            secants = sorted(set(cells) - full_tangent)
            if len(tangent) < 5 or len(secants) not in (1, 2):
                continue
            if len(secants) == 1 and len(tangent) != 6:
                continue
            genus = 0
            if len(secants) == 2:
                p = sp.Matrix(cross(*map(form, secants)))
                genus = int((p.T*primal*p)[0] != 0)
            field = conic_field(dual, primal, tangent, cells)
            components = 2**(len(cells) - 1 - len(secants))
            key = polynomial_key(cells, eq)
            census[key] = (name, 2, genus, 2**len(secants), components, field, False, False)
    return census


def exact_equation(text):
    return sp.sympify(text.split('=')[0], locals={'m': M, 'S': S, 'D': D})


def check_corrected_models(records):
    count = 0
    for row in records:
        if 'component_model_forms' not in row:
            continue
        kappa = next(iter(row['tangency_constants'].values()))
        assert row['kappa_0'] == square_class(kappa)
        for corrected, original in zip(row['component_model_forms'], row['transversal_forms_on_conic'], strict=True):
            assert sp.expand(sp.sympify(corrected) - row['kappa_0']*sp.sympify(original)) == 0
        count += 1
    return count


def main():
    independent = independent_catalogue()
    tracks = ROOT / 'search'
    subject = json.loads((LS / 'curves.json').read_text())['records']
    comparison = {}
    for r in json.loads((tracks / 'low-degree/census.json').read_text())['records']:
        if r['k'] >= 7 and r['curve_type'] in ('line', 'conic') and r['curve_field'] == 'Q':
            key = polynomial_key(r['cells'], exact_equation(r['equation']))
            assert key not in comparison, key
            comparison[key] = r
    seen = set()
    counts = Counter()
    nontrivial_pivots = []
    missing = []
    for row in subject:
        key = polynomial_key(row['cells'], exact_equation(row['plane_image']))
        assert key not in seen, row['id']
        seen.add(key)
        name, degree, genus, lift_degree, count, field, cell_line, degenerate = independent[key]
        assert (name, degree, genus, lift_degree, count, field, cell_line, degenerate) == (
            row['config'], row['plane_degree'], row['genus'], row['map_degree'], row['components_in_orbit'],
            frozenset(row['square_class_group']), bool(row.get('vanishing_cells')), row['degenerate']), row['id']
        assert row['degree_P6']*2 == degree*lift_degree, row['id']
        assert row['galois_stable_member'] == (field == {1}), row['id']
        if name.startswith('7'):
            generators = {'7a': (-1, 2), '7f': (-1, 3)}.get(name, (-1, 2, 3))
            assert field <= square_group(generators), row['id']
        if field == {1}:
            assert degree == 1 and degenerate and not cell_line, row['id']
        counts[name, degree, genus, cell_line, row['degree_P6']] += 1
        if 'transversal_forms_on_conic' in row:
            kappa = next(iter(row['tangency_constants'].values()))
            if square_class(kappa) not in field:
                nontrivial_pivots.append(row['id'])
        if cell_line:
            assert key not in comparison, row['id']
            missing.append(row['id'])
            continue
        ref = comparison[key]
        assert (genus, lift_degree, count, field, degenerate) == (
            ref['genus'], 2**ref['r'], ref['components'], square_group(ref['field_generators']), bool(ref['degenerate'])
        ), row['id']
        assert ref['B'] == ((3 + genus) if degree == 1 else (3 + genus if lift_degree == 4 else 2)), row['id']
    assert seen == independent.keys()
    compared_expected = {k for k, r in comparison.items() if r['curve_type'] == 'line' or r['r'] <= 2}
    assert seen & comparison.keys() == compared_expected
    print('config: conics over ordinary/cell lines, over conics; quartics over ordinary/cell lines, over conics (g=1/g=0)')
    for name in configs():
        columns = ((1, 0, False, 2), (1, 0, True, 2), (2, 0, False, 2),
                   (1, 1, False, 4), (1, 1, True, 4), (2, 1, False, 4), (2, 0, False, 4))
        print(name, *(counts[name, *column] for column in columns))
    print(f'{len(seen)} independent matches; {len(seen)-len(missing)} direct low-degree census matches')
    print(f'{len(missing)} intentional cell-line gaps in low-degree census: {", ".join(missing)}')
    print(f'{len(nontrivial_pivots)} records have a nonsquare common tangent factor in their displayed parametrization: {", ".join(nontrivial_pivots)}')
    pencils = json.loads((LS / 'pencils.json').read_text())['records']
    normalized = check_corrected_models(pencils)
    copied = check_corrected_models(subject)
    print(f'{normalized} normalized pencil records, {copied} normalized merged catalogue records')


if __name__ == '__main__':
    main()
