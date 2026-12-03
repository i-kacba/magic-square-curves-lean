"""Recompute the three K3 point-count certificates and match Table 2 of arXiv:2609.09351v1."""

import json
from itertools import combinations, product
from pathlib import Path

from sage.all import GF, QQ, PolynomialRing


BOARD = ((1, 0), (-1, -1), (0, 1), (-1, 1), (0, 0), (1, -1), (0, -1), (1, 1), (-1, 0))
# Each entry lists the white squares in the corresponding picture in Figure 2.
RELEASED = (
    (5, 7, 8), (0, 4, 8), (3, 4, 5), (0, 2, 7),
    (0, 1, 2), (0, 2, 8), (0, 1, 7), (0, 3, 7),
    (0, 1, 4), (0, 1, 6), (0, 1, 8), (0, 2, 4),
    (0, 5, 7), (1, 3, 7), (0, 4, 5), (1, 3, 4),
)
TABLE_RANKS = (19, 20, 20, 20, 20, 20, 19, 18, 18, 19, 19, 19, 20, 19, 18, 19)


def orbit(cells):
    return {
        frozenset((sign_i * cell[swap], sign_j * cell[1 - swap]) for cell in cells)
        for swap, sign_i, sign_j in product((0, 1), (-1, 1), (-1, 1))
    }


def table_match(types):
    entries = {}
    seen = set()
    for number, (released, rank) in enumerate(zip(RELEASED, TABLE_RANKS), 1):
        chosen = frozenset(cell for index, cell in enumerate(BOARD) if index not in released)
        configurations = orbit(chosen)
        assert not (configurations & seen)
        seen.update(configurations)
        name = next(name for name, cells in types.items() if cells in configurations)
        entries[name] = (number, len(configurations), rank)
        print(f'orbit {number:2d} = {name}, size {len(configurations)}, Table 2 rank {rank}')
    assert len(seen) == 84 and len(entries) == 16
    assert {name: entries[name][1] for name in ('6e', '6g', '6n')} == dict.fromkeys(('6e', '6g', '6n'), 8)
    total_transcendental_rank = sum(size * (22 - rank) for _, size, rank in entries.values())
    assert total_transcendental_rank == 256
    assert 766 - total_transcendental_rank - 9 * 6 == 456
    return entries


def character_sum(cells, q):
    field = GF(q, 'a')
    elements = list(field)
    chi = dict.fromkeys(elements, -1)
    for value in elements:
        chi[value**2] = 1
    chi[field.zero()] = 0

    # Charts (m:1:D), (m:0:1) and the remaining point (1:0:0).
    total = 1
    for direction in elements:
        shifts = [i + j * direction for i, j in cells]
        for m in elements:
            value = 1
            for shift in shifts:
                value *= chi[m + shift]
            total += value
    for m in elements:
        value = 1
        for _, j in cells:
            value *= chi[m + j]
        total += value
    return total


def triple_count(cells, modulus=None):
    determinants = [
        (j - i) * (v - s) - (k - i) * (u - s)
        for (i, s), (j, u), (k, v) in combinations(cells, 3)
    ]
    if modulus:
        determinants = [determinant % modulus for determinant in determinants]
    return determinants.count(0)


def reciprocal_candidates(traces, p, dimension):
    powers = [QQ(trace) / p**r for r, trace in enumerate(traces, 1)]
    coefficients = [QQ(1)]
    for j in range(1, len(powers) + 1):
        coefficients.append(-sum(coefficients[j - r] * powers[r - 1] for r in range(1, j + 1)) / j)
    polynomials = []
    x = PolynomialRing(QQ, 'x').gen()
    for sign in (-1, 1):
        candidate = [None] * (dimension + 1)
        for index, value in enumerate(coefficients):
            candidate[index] = value
        for index, value in enumerate(coefficients):
            other = dimension - index
            if candidate[other] not in (None, sign * value):
                break
            candidate[other] = sign * value
        else:
            assert None not in candidate
            polynomials.append(sum(value * x**(dimension - index) for index, value in enumerate(candidate)))
    return polynomials


def check_reduction(name, cells, p, depth, expected_traces, expected_cyclotomic_degree):
    triples = triple_count(cells)
    assert triple_count(cells, p) == triples
    # Distinct cells have distinct lines modulo these primes.
    assert len({(i % p, j % p) for i, j in cells}) == 6
    traces = [character_sum(cells, p**r) for r in range(1, depth + 1)]
    assert traces == expected_traces
    polynomials = reciprocal_candidates(traces, p, 6 - triples)
    assert len(polynomials) == 1
    polynomial = polynomials[0]
    cyclotomic_degree = 0
    for factor, exponent in polynomial.factor():
        if factor.is_cyclotomic():
            cyclotomic_degree += factor.degree() * exponent
        else:
            assert any(coefficient.denominator() != 1 for coefficient in factor.list())
    assert cyclotomic_degree == expected_cyclotomic_degree
    assert 16 + triples + cyclotomic_degree == 18
    print(f'{name} p={p}, traces {traces}, normalized polynomial {polynomial.factor()}, upper bound 18')


def main():
    source = Path(__file__).resolve().parents[2] / 'surfaces/invariants/configurations.json'
    data = json.loads(source.read_text())['configurations']
    types = {row['name']: frozenset(map(tuple, row['cells'])) for row in data if row['k'] == 6}
    table_match(types)
    check_reduction('6e', types['6e'], 5, 2, [0, -60], 0)
    check_reduction('6g', types['6g'], 11, 2, [-12, -252], 0)
    check_reduction('6n', types['6n'], 7, 3, [3, -75, 531], 1)
    assert sorted(j for _, j in types['6n']) == [-1, -1, 0, 0, 1, 1]
    assert 766 - (60 * 2 + 24 * 4) - 9 * 6 == 496


if __name__ == '__main__':
    main()
