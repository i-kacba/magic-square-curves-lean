"""Verify Weierstrass fibres and identify two of the quotient K3 double planes."""

import json
from itertools import permutations
from math import gcd
from pathlib import Path

import sympy as sp


def cross(u, v):
    return tuple(u[(i+1) % 3]*v[(i+2) % 3]-u[(i+2) % 3]*v[(i+1) % 3] for i in range(3))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def normalize(values):
    first = next(value for value in values if value)
    divisor = gcd(*values) * (1 if first > 0 else -1)
    return tuple(value//divisor for value in values)


def frames(points):
    for indices in permutations(range(len(points)), 4):
        u, v, w, z = [points[index] for index in indices]
        rows = (cross(v, w), cross(w, u), cross(u, v))
        scales = [dot(row, z) for row in rows]
        if dot(rows[0], u) == 0 or 0 in scales:
            continue
        scaled = [[x*scales[(i+1) % 3]*scales[(i+2) % 3] for x in row] for i, row in enumerate(rows)]
        sig = tuple(sorted(normalize(tuple(dot(row, p) for row in scaled))
                           for i, p in enumerate(points) if i not in indices))
        yield sig, scaled


def signature(points):
    return min(frames(points), key=lambda pair: pair[0])


def branch_matches():
    configurations = Path(__file__).resolve().parents[2] / 'surfaces/invariants/configurations.json'
    rows = json.loads(configurations.read_text())['configurations']
    six = {c['name']: [(1, i, j) for i, j in c['cells']] for c in rows if c['k'] == 6}
    signatures = {name: signature(points) for name, points in six.items()}
    for name, lines in (
        ('8a+', ((0, 1, 0), (1, -1, 0), (0, 0, 1), (2, 1, -1), (-2, 1, -1), (1, 0, 0))),
        ('8c+', ((0, 1, 0), (1, -1, 0), (0, 0, 1), (2, 1, -1), (-2, 1, -1), (1, 1, 0))),
    ):
        tag, matrix = signature(lines)
        answers = []
        for six_name, (six_tag, six_matrix) in signatures.items():
            if tag == six_tag:
                answers.append(six_name)
                transformation = sp.Matrix(six_matrix).inv() * sp.Matrix(matrix)
                print(name, six_name, 'dual map', transformation.tolist())
        print(name, 'matching types', answers)


def arrangement_groups():
    from itertools import product
    for name, released, expected in (('8a', (1, 0), 2), ('8b', (1, 1), 2), ('8c', (0, 0), 8)):
        points = [(1, i, j) for i, j in product(range(-1, 2), repeat=2) if (i, j) != released]
        signatures = list(frames(points))
        chosen = signatures[0][0]
        order = sum(sig == chosen for sig, _ in signatures)
        assert order == expected
        print(name, 'projective symmetry order', order)


def fibre_data():
    s, x = sp.symbols('s x')
    models = {}
    for name, a, d in (('8a', 1, 1-s), ('8b', 2, 1-s), ('8c', 1, 1-s**2)):
        b, c = (a+s)**2, (a-s)**2
        models[name+'+'] = (sp.prod(x+d*f for f in (1, b, c)), 2)
        if name != '8c':
            models[name+'-'] = (sp.prod(x-d*f for f in (b*c, b, c)), 3)
    d, r = s*(1-s), (1-s)**2
    models['8c0'] = ((x-d*r)*(x*x-2*d*(1+s)*x+d*d*r), 2)
    for name, (model, chi) in models.items():
        cubic = sp.Poly(model, x)
        c4 = sp.factor(16*(cubic.nth(2)**2-3*cubic.nth(1)))
        delta = sp.factor(16*sp.discriminant(cubic, x))
        orders = (12*chi-sp.degree(delta, s), 4*chi-sp.degree(c4, s))
        print(name, 'Delta', delta, 'c4', c4, 'infinity (Delta,c4)', orders)


if __name__ == '__main__':
    branch_matches()
    arrangement_groups()
    fibre_data()
