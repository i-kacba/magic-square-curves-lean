"""Recompute the line projections and their component fields via plane curves."""
import json
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "exotic/second/data"
CELLS = tuple(product(range(-1, 2), repeat=2))
FORMS = tuple(sp.Matrix([1, i, j]) for i, j in CELLS)
TRIPLES = {
    indices for indices in combinations(range(9), 3)
    if sp.Matrix.hstack(*(FORMS[i] for i in indices)).det() == 0
}
s, t = sp.symbols("s t")


def projective_key(v):
    a = next(a for a in v if a)
    return tuple(x / a for x in v)


def square_class(q):
    num, den = sp.Rational(q).as_numer_denom()
    return (-1 if num < 0 else 1) * sp.prod(
        p for p, power in sp.factorint(abs(num * den)).items() if power % 2
    )


def conic_param(indices):
    rows = [[1, 2*i, 2*j, i*i, 2*i*j, j*j] for i, j in (CELLS[c] for c in indices)]
    (coeffs,) = sp.Matrix(rows).nullspace()
    a, b, c, d, e, f = coeffs
    dual = sp.Matrix([[a, b, c], [b, d, e], [c, e, f]])
    assert dual.det()
    primal = dual.adjugate()
    point = dual * FORMS[indices[0]]
    pivot = next(i for i, a in enumerate(point) if a)
    direction = sp.Matrix([s, t])
    direction = sp.Matrix([0 if i == pivot else direction[i - (i > pivot)] for i in range(3)])
    parametrisation = 2 * point.dot(primal * direction) * direction - direction.dot(primal * direction) * point
    assert sp.expand(parametrisation.dot(primal * parametrisation)) == 0
    return parametrisation


def parity_data(param):
    out = {}
    for cell, form in enumerate(FORMS):
        polynomial = sp.expand(form.dot(param))
        if polynomial:
            constant, factors = sp.factor_list(polynomial, s, t)
            mask = frozenset(factor for factor, exponent in factors if exponent % 2)
            out[cell] = (constant, mask)
    return out


def cover(indices, data):
    active = [data[i] for i in indices if i in data]
    branches = frozenset.union(*(mask for _, mask in active))
    # Even subsets of active cells define projective Kummer relations.
    relations = 0
    classes = set()
    for count in range(0, len(active) + 1, 2):
        for subset in combinations(active, count):
            mask = frozenset()
            constant = sp.S.One
            for coeff, odd in subset:
                mask ^= odd
                constant *= coeff
            if not mask:
                relations += 1
                classes.add(square_class(constant))
    degree = (1 << (len(active) - 1)) // relations
    # At a point some active form is nonzero, so any odd form gives inertia.
    places = sum(sp.Poly(factor, s, t).total_degree() for factor in branches)
    assert degree * places % 4 == 0
    genus = 1 - degree + degree * places // 4
    assert genus >= 0
    return degree, genus, relations, classes


def plane_images(indices, ntriples):
    if ntriples == 0:
        yield 2, conic_param(indices)
    crossings = {
        projective_key(FORMS[i].cross(FORMS[j])) for i, j in combinations(indices, 2)
    }
    candidates = {projective_key(FORMS[i]) for i in indices}
    for point, other in combinations(sorted(crossings), 2):
        candidates.add(projective_key(sp.Matrix(point).cross(sp.Matrix(other))))
    for line in sorted(candidates):
        p, q = sp.Matrix([line]).nullspace()
        roots = {
            projective_key(sp.Matrix([form.dot(p), form.dot(q)]))
            for form in (FORMS[i] for i in indices)
            if form.dot(p) or form.dot(q)
        }
        if len(roots) == 2:
            yield 1, s * p + t * q


summary = json.loads((DATA / "as_lines_summary.json").read_text())
five_sets = list(combinations(range(9), 5))
line_rows = {}
for file in ("as_lines_all.jsonl", "as_lines_seed2.jsonl"):
    by_projection = {}
    for data in (DATA / file).read_text().splitlines():
        row = json.loads(data)
        if "orbit_size" not in row:
            continue
        indices = tuple(CELLS.index(tuple(c)) for c in row["five_set"])
        histogram = by_projection.setdefault(indices, Counter())
        histogram[row["orbit_size"], row["genus"], row["component_degree"]] += 1
    for indices, histogram in by_projection.items():
        previous = line_rows.get(indices, Counter())
        if sum(o*n for (o, _, _), n in histogram.items()) > sum(o*n for (o, _, _), n in previous.items()):
            line_rows[indices] = histogram

types = Counter()
distribution = Counter()
field_degrees = Counter()
all_classes = set()
orbits = lines = component_occurrences = 0
sampled = set()
for index, indices in enumerate(five_sets):
    ntriples = sum(set(triple) <= set(indices) for triple in TRIPLES)
    types[ntriples] += 1
    found = Counter()
    samples = []
    for plane_d, param in plane_images(indices, ntriples):
        data = parity_data(param)
        nbase, gbase, count, line_classes = cover(indices, data)
        assert (gbase, nbase * plane_d) == (0, 2)
        nfull, genus, full_count, full_classes = cover(range(9), data)
        assert line_classes <= full_classes
        assert nfull % nbase == 0 and full_count % count == 0
        degree = nfull * plane_d // 2
        orbit_size = len(line_classes)
        assert count % orbit_size == 0
        found[orbit_size, genus, degree] += count // orbit_size
        distribution[genus, degree] += count
        field_degrees[len(full_classes)] += full_count
        all_classes |= full_classes
        component_occurrences += full_count
        orbits += count // orbit_size
        lines += count
        samples.append((plane_d, count, sorted(line_classes), sorted(full_classes), genus, degree))
    assert found == line_rows[indices], (index, found, line_rows[indices])
    assert sum(o * n for (o, _, _), n in found.items()) == {0: 16, 1: 8, 2: 4}[ntriples]
    if ntriples not in sampled:
        print(f"sample {index}, {ntriples} triples, cells {indices}: {samples}")
        sampled.add(ntriples)

assert types == {0: 28, 1: 76, 2: 22}
assert (lines, orbits) == (summary["lines"], summary["line_orbits"]) == (1144, 624)
assert distribution == {(0, 2): 288, (1, 4): 24, (5, 8): 400, (13, 16): 64, (17, 16): 368}
assert all_classes <= {-6, -3, -2, -1, 1, 2, 3, 6}
compositum = {square_class(sp.prod(subset)) for count in range(len(all_classes) + 1)
              for subset in combinations(sorted(all_classes), count)}
assert compositum == {-6, -3, -2, -1, 1, 2, 3, 6}
print(f"projection counts by number of triples: {dict(sorted(types.items()))}")
print(f"all {lines} lines in {orbits} line orbits matched by projection, orbit size, genus and degree")
print(f"distribution (genus, degree): {dict(sorted(distribution.items()))}")
print(f"{component_occurrences} component occurrences by field degree: {dict(sorted(field_degrees.items()))}")
print(f"square classes occurring in component fields: {sorted(all_classes)}")
print(f"compositum square classes: {sorted(compositum)}")
