"""Audit the Auel–Singer companion matrix using exact local data from its curve equations."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
import re

from flint import fmpz_mat
import numpy as np


COORDINATES = 'abcdmefgh'
CELLS = ((1, 0), (-1, -1), (0, 1), (-1, 1), (0, 0), (1, -1), (0, -1), (1, 1), (-1, 0))
RADICALS = {'i': 1, 'sqrt2': 2, 'sqrt3': 4}
# Bit masks of i, sqrt(2), sqrt(3), with squares -1, 2, 3 respectively.
SQUARE_FACTORS = np.array([1, -1, 2, -2, 3, -3, 6, -6], dtype=np.int64)
ROOT_MASK = {0: 0, 1: 0, -1: 1, 2: 2, -2: 3}


def cross(u, v):
    return tuple(u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
                 for i in range(3))


def plane_points():
    lines = [(1, i, j) for i, j in CELLS]
    triples = {}
    for u, v in combinations(lines, 2):
        point = cross(u, v)
        divisor = gcd(*point) * (1 if next(x for x in point if x) > 0 else -1)
        point = tuple(x // divisor for x in point)
        values = tuple(sum(a * b for a, b in zip(line, point)) for line in lines)
        if values.count(0) == 3:
            triples[point] = values
    assert len(triples) == 8
    return triples


def nodes():
    triples = plane_points()
    weights, masks, vanishing = [], [], []
    for values in triples.values():
        zeros = tuple(i for i, value in enumerate(values) if value == 0)
        nonzeros = [i for i, value in enumerate(values) if value]
        for signs in product((-1, 1), repeat=5):
            weight = [0] * 9
            for index, sign in zip(nonzeros, (1, *signs)):
                weight[index] = sign
            weights.append(weight)
            masks.append([ROOT_MASK[value] for value in values])
            vanishing.append(zeros)
    assert len(weights) == 256
    return np.array(weights), np.array(masks), np.array(vanishing)


def parse_polynomial(expression):
    def distribute(match):
        outer, group, variable = match.groups()
        expanded = []
        for term in re.findall(r'[+-]?[^+-]+', group):
            sign = '-' if (outer == '-') != term.startswith('-') else '+'
            expanded.append(sign + term.lstrip('+-') + '*' + variable)
        return ''.join(expanded)

    expression = ''.join(expression.split())
    expression = re.sub(r'([+-]?)\(([^()]*)\)\*([abcdmefgh])', distribute, expression)
    terms = []
    for term in re.findall(r'[+-]?[^+-]+', expression):
        coefficient = Fraction(-1 if term.startswith('-') else 1)
        exponents = [0] * 9
        radical = 0
        for factor in term.lstrip('+-').split('*'):
            if factor in RADICALS:
                assert not radical & RADICALS[factor]
                radical |= RADICALS[factor]
            elif factor[0] in COORDINATES:
                variable, separator, power = factor.partition('^')
                exponents[COORDINATES.index(variable)] += int(power) if separator else 1
            else:
                coefficient *= Fraction(factor)
        terms.append((coefficient, radical, tuple(exponents)))
    denominator = lcm(*(coefficient.denominator for coefficient, _, _ in terms))
    return [(int(coefficient * denominator), radical, powers) for coefficient, radical, powers in terms]


def read_inputs(directory):
    components = [
        [parse_polynomial(expression) for expression in row.strip().split(',')]
        for row in re.findall(r'\[([^][]*)\]', (directory / 'Comps.m').read_text())
    ]
    matrix = np.array([
        list(map(int, row.split()))
        for row in re.findall(r'\[([^][]*)\]', (directory / 'IntersectionMatrix.m').read_text())
    ], dtype=np.int64)
    assert len(components) == 948 and matrix.shape == (1204, 1204)
    assert (matrix == matrix.T).all()
    return components, matrix


def multiply(x, y):
    result = [0] * 8
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            result[i ^ j] += a * b * int(SQUARE_FACTORS[i & j])
    return tuple(result)


def proportional(u, v):
    pivot = next(i for i, value in enumerate(u) if any(value))
    return all(multiply(u[pivot], value) == multiply(v[pivot], u[j]) for j, value in enumerate(v))


def node_multiplicities(components, coupling):
    weights, masks, vanishing = nodes()
    point_indices = np.arange(len(weights))

    @cache
    def monomial(radical, exponents):
        values = np.ones(len(weights), dtype=np.int64)
        radicals = np.full(len(weights), radical, dtype=np.int64)
        for column, exponent in enumerate(exponents):
            for _ in range(exponent):
                factor = masks[:, column]
                values *= weights[:, column] * SQUARE_FACTORS[radicals & factor]
                radicals ^= factor
        return values, radicals

    def evaluate(polynomial, derivative=None):
        output = np.zeros((len(weights), 8), dtype=np.int64)
        for coefficient, radical, powers in polynomial:
            if derivative is not None:
                if powers[derivative] == 0:
                    continue
                coefficient *= powers[derivative]
                powers = tuple(power - (column == derivative) for column, power in enumerate(powers))
            values, radicals = monomial(radical, powers)
            output[point_indices, radicals] += coefficient * values
        return output

    multiplicities = np.zeros(coupling.shape, dtype=np.int64)
    for index, curve in enumerate(components):
        on_curve = np.logical_and.reduce([~evaluate(poly).any(axis=1) for poly in curve])
        assert on_curve.sum() == coupling[index].sum(), index + 1
        if not on_curve.any():
            continue
        partials = [[evaluate(poly, int(column)) for column in range(9)] for poly in curve]
        for point in np.flatnonzero(on_curve):
            cols = vanishing[point]
            gradients = [
                tuple(tuple(map(int, derivatives[column][point])) for column in cols)
                for derivatives in partials
            ]
            nonzero = [gradient for gradient in gradients if any(any(value) for value in gradient)]
            assert nonzero, (index + 1, point)
            if any(not proportional(nonzero[0], row) for row in nonzero[1:]):
                multiplicities[index, point] = 1
            else:
                # The vanishing cells are the endpoints and midpoint of a grid progression.
                midpoint = next(j for j in range(3) if all(
                    2 * CELLS[cols[j]][k] == sum(CELLS[cols[h]][k] for h in range(3) if h != j)
                    for k in range(2)
                ))
                dual_value = [0] * 8
                for j, vector in enumerate(nonzero[0]):
                    coefficient = -1 if j == midpoint else 2
                    dual_value = [a + coefficient * b for a, b in zip(dual_value, multiply(vector, vector))]
                assert any(dual_value), (index + 1, point, 'tangent plane section')
                multiplicities[index, point] = 2

    # Recover the companion's node ordering from the incidence vectors.
    columns = {bytes(column): j for j, column in enumerate(coupling.T.astype(np.uint8))}
    assert len(columns) == 256
    reordered = np.zeros_like(multiplicities)
    for j in range(256):
        order = columns[bytes((multiplicities[:, j] > 0).astype(np.uint8))]
        reordered[:, order] = multiplicities[:, j]
    assert np.array_equal(reordered > 0, coupling)
    return reordered


def rank(matrix):
    # Eliminate the disjoint (-2)-curves by a Schur complement over Q.
    n = len(matrix) - 256
    assert np.array_equal(matrix[n:, n:], -2 * np.eye(256, dtype=np.int64))
    coupling = matrix[:n, n:]
    complement = 2 * matrix[:n, :n] + coupling @ coupling.T
    return 256 + fmpz_mat(complement.tolist()).rank()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('companion', type=Path, help='directory containing Comps.m and IntersectionMatrix.m')
    parser.add_argument('--witness-only', action='store_true', help='check the two published matrix entries')
    args = parser.parse_args()
    components, matrix = read_inputs(args.companion)
    n = len(components)
    original = matrix[:n, :n]
    before = Counter(
        int(original[i, j]) for i, j in combinations(range(n), 2)
        if original[i, j] < 0 and not original[i, j] == original[i, i] == original[j, j]
    )
    print('Impossible negative off-diagonal entries:', dict(sorted(before.items())), flush=True)
    assert before == {-1: 1024, -2: 512, -4: 512}
    assert [original[0, 0], original[672, 672], original[0, 672]] == [-8, -16, -1]
    assert original[330, 672] == 0
    assert [k + 1 for k in range(n, n + 256) if matrix[0, k] and matrix[672, k]] == [993]
    assert [k + 1 for k in range(n, n + 256) if matrix[330, k] and matrix[672, k]] == [987, 993]
    if args.witness_only:
        return

    coupling = matrix[:n, n:]
    assert ((coupling == 0) | (coupling == 1)).all()
    mult = node_multiplicities(components, coupling)
    affected = (mult == 2).sum(axis=1)
    print('Curve/node incidences by multiplicity:', Counter(int(m) for m in mult.flat if m), flush=True)
    print('Number of nodes of each singular curve:', Counter(int(k) for k in affected if k), flush=True)
    parity = mult % 2
    correction = (mult @ mult.T - parity @ parity.T) // 2
    corrected = matrix.copy()
    corrected[:n, :n] += correction
    np.fill_diagonal(corrected[:n, :n], original.diagonal() - 2 * affected)
    corrected[:n, n:] = mult
    corrected[n:, :n] = mult.T
    assert corrected[0, 672] == 0 and corrected[330, 672] == 2
    print('Original rank:', rank(matrix), flush=True)
    print('Rank after local corrections:', rank(corrected), flush=True)
    print('Negative off-diagonal entries after local correction:',
          sum(corrected[i, j] < 0 for i, j in combinations(range(n), 2)), flush=True)


if __name__ == '__main__':
    main()
