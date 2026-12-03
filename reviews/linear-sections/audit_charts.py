"""Independently form and solve an exact, stratified sample of plane charts."""
import argparse
from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json
from math import gcd
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
LS = ROOT / 'search/linear-sections'
GRID = list(product(range(-1, 2), repeat=2))


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def primitive(v):
    content = gcd(*v)
    sign = 1 if next(x for x in v if x) > 0 else -1
    return tuple(sign*x//content for x in v)


def form(cell):
    return (1, *cell)


def configs():
    records = json.loads((ROOT / 'surfaces/invariants/configurations.json').read_text())
    return {r['name']: tuple(map(tuple, r['cells'])) for r in records['configurations'] if r['k'] >= 7}


@cache
def arrangement_lines():
    points = {primitive(cross(form(a), form(b))) for a, b in combinations(GRID, 2)}
    return sorted({primitive(cross(a, b)) for a, b in combinations(sorted(points), 2)})


def zero_groups(cells, line):
    groups = {}
    omitted = []
    for c in cells:
        point = cross(form(c), line)
        if any(point):
            groups.setdefault(primitive(point), []).append(c)
        else:
            omitted.append(c)
    return list(groups.values()), omitted


def chart_prediction(cells, basis):
    result = 0
    for line in arrangement_lines():
        groups, omitted = zero_groups(cells, line)
        if len(groups) == 3 and all(len(set(g) & set(basis)) == 1 for g in groups):
            result += 2**(len(cells) - len(omitted) - 3)
    for sign in (-1, 1):
        tangent = {c for c in GRID if c[0] != sign*c[1]}
        if tangent <= set(cells) and (set(cells) - tangent) <= set(basis):
            result += 32
    return result


def solve(cells, basis):
    rows = list(map(form, basis))
    dual = [cross(rows[(i+1) % 3], rows[(i+2) % 3]) for i in range(3)]
    det = dot(rows[0], dual[0])
    assert det
    offsets = [[Fraction(dot(form(c), v), det) for v in dual] for c in cells if c not in basis]
    monomials = [(i, j) for i in range(3) for j in range(i, 3)]
    terms = []
    variables = []
    for k, coefficients in enumerate(offsets):
        a = [f'w{k}{i}' for i in range(3)]
        variables.extend(a)
        terms.append([f'({a[i]}^2-({coefficients[i]}))' if i == j else f'({a[i]}*{a[j]})'
                      for i, j in monomials])
    equations = []
    for k, row in enumerate(terms[1:], 1):
        scale = f's{k}'
        variables.append(scale)
        equations.extend(f'{b}-{scale}*{a}' for a, b in zip(terms[0], row))
    singular_source = (
        'LIB "primdec.lib";\noption(redSB);\n'
        f'ring R=0,({",".join(variables)}),dp;\n'
        f'ideal I={",".join(equations)};\n'
        'ideal G=std(I); int d=dim(G); print(d);\n'
        'if(d==0){ print(vdim(G)); ideal H=std(radical(G)); print(vdim(H)); }\n'
        'quit;\n'
    )
    p = subprocess.run([os.environ.get('SINGULAR', 'Singular'), '-q'], input=singular_source,
                       text=True, capture_output=True, timeout=160, check=True)
    try:
        values = list(map(int, p.stdout.split()))
    except ValueError as exc:
        raise RuntimeError(f'Unexpected Singular output: {p.stdout}\n{p.stderr}') from exc
    assert values == [-1] or (len(values) == 3 and values[0] == 0), values
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('names', nargs='*')
    args = parser.parse_args()
    published = {(r['config'], tuple(map(tuple, r['B']))): r
                 for r in json.loads((LS / 'planes_groebner_seven.json').read_text())}
    count = empty = 0
    all_basis_keys = set()
    canonical = configs()
    for name in args.names or [f'7{x}' for x in 'abcdefgh']:
        cells = canonical[name]
        strata = {}
        for basis in combinations(sorted(cells), 3):
            if dot(form(basis[0]), cross(form(basis[1]), form(basis[2]))):
                prediction = chart_prediction(cells, basis)
                entry = published[name, basis]
                assert entry['predicted'] == prediction
                assert (entry['dim'], entry['solutions']) == ((0, prediction) if prediction else (-1, -1))
                all_basis_keys.add((name, basis))
                strata.setdefault(prediction, []).append(basis)
        selected = [(n, rows[len(rows)//2]) for n, rows in sorted(strata.items())]
        candidates = sorted((n, b) for n, rows in strata.items() for b in rows if (n, b) not in selected)
        while len(selected) < 4:
            selected.append(candidates.pop(len(candidates)//2))
        for prediction, basis in sorted(selected):
            expected = published[name, basis]
            observed = solve(cells, basis)
            assert (observed[-1] if observed[0] == 0 else 0) == prediction, (name, basis, observed, prediction)
            reference = [expected[k] for k in ('dim', 'vdim', 'solutions')] if prediction else [-1]
            assert observed == reference, (name, basis, observed, reference)
            print(name, basis, prediction, observed, flush=True)
            count += 1
            empty += int(observed == [-1])
    if not args.names:
        assert len(all_basis_keys) == len(published) == 253 and all_basis_keys == published.keys()
    print(f'{count} exact chart matches ({empty} empty), {len(all_basis_keys)} reported chart predictions checked')


if __name__ == '__main__':
    main()
