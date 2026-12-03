"""Exact checks for the line arrangement and the genus-one degree bound."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd


def check_arrangement():
    cells = tuple(product(range(-1, 2), repeat=2))
    intersections = {}
    for (i, j), (k, ell) in combinations(cells, 2):
        # Cross product of the line coefficient vectors (1, i, j), (1, k, ell).
        point = (i * ell - j * k, j - ell, k - i)
        common = gcd(*point)
        if next(coordinate for coordinate in point if coordinate) < 0:
            common = -common
        point = tuple(coordinate // common for coordinate in point)
        intersections.setdefault(point, set()).update(((i, j), (k, ell)))

    counts = Counter(len(lines) for lines in intersections.values())
    assert counts == {2: 12, 3: 8}
    progressions = set()
    for (i, j), (k, ell) in combinations(cells, 2):
        if (i + k) % 2 == (j + ell) % 2 == 0:
            middle = ((i + k) // 2, (j + ell) // 2)
            progressions.add(frozenset(((i, j), middle, (k, ell))))
    triple_sets = {frozenset(lines) for lines in intersections.values() if len(lines) == 3}
    assert progressions == triple_sets
    triple_points_per_line = Counter(sum(cell in lines for lines in triple_sets) for cell in cells)
    assert triple_points_per_line == {2: 4, 3: 4, 4: 1}

    e_line_strata = 2 * len(cells) - sum(size * count for size, count in counts.items())
    e_complement = 3 - e_line_strata - sum(counts.values())
    e_nodal = 256 * e_complement + 128 * e_line_strata + 64 * counts[2] + 32 * counts[3]
    nodes = 32 * counts[3]
    assert (e_complement, e_line_strata, e_nodal, nodes) == (13, -30, 512, 256)
    print(f'{counts[3]} triple points, {counts[2]} double points, {nodes} nodes, e(V) = {e_nodal}')


def scaled_coefficients(degree, total_multiplicity):
    # Coefficients of 32 times the divided forms at S2 = S1**2 / 8 and r = 128*S1.
    d, s = degree, total_multiplicity
    quadratic = 16 * d**2 + 72 * d
    return (
        (quadratic - 2 * s**2, -96 * d, 216),         # Minimal resolution.
        (quadratic - 12 * s, -96 * d + 24 * s, 72),   # Smooth double cover.
        (quadratic - 2 * s**2, -96 * d + 8 * s, 136), # Its blow-up.
    )


def nonnegative_on_unit_interval(a, b, c):
    assert b < 0 < c
    if 2 * a <= -b:
        return a + b + c >= 0  # The minimum is at 1.
    return 4 * a * c >= b**2    # The vertex is in (0, 1).


def check_finite_range():
    largest = {}
    boundary_survivors = []
    for degree in range(1, 154):
        for total_multiplicity in range(3 * degree + 1):
            coefficients = scaled_coefficients(degree, total_multiplicity)
            if all(nonnegative_on_unit_interval(*form) for form in coefficients):
                largest[total_multiplicity] = degree
                if degree >= 150:
                    boundary_survivors.append((degree, total_multiplicity))

    table = [largest[s] for s in range(13)]
    assert max(largest.values()) == 152
    assert boundary_survivors == [(150, 171), (151, 172), (152, 173)]
    assert table == [4, 5, 6, 7, 7, 8, 9, 10, 11, 12, 12, 13, 14]
    print(f'Boundary survivors (d, S1) = {boundary_survivors}')
    print(f'D(0..12) = {table}')


def check_real_boundary():
    # The integer scan at d = 153 is needed. A rational S1 survives.
    degree = 153
    total_multiplicity = Fraction(348249, 2000)
    coefficients = scaled_coefficients(degree, total_multiplicity)
    gaps = [4 * a * c - b**2 for a, b, c in coefficients]
    assert all(0 < -b < 2 * a for a, b, _ in coefficients)
    assert all(gap > 0 for gap in gaps)
    print(f'Relaxed real survivor (d, S1) = ({degree}, {total_multiplicity})')
    print('Positive vertex discriminant gaps:', *(str(gap) for gap in gaps))


def check_tail():
    # At d = 154 the Z test increases up to the split in S1/d.
    # The Z' test decreases from the split onward. Both decrease with d.
    degree = 154
    split = Fraction(91, 80)
    cover_c = Fraction(21, 10)
    blowup_c = Fraction(25, 8)
    assert 0 < split < 3 and 0 < cover_c < degree and 0 < blowup_c < degree
    assert cover_c < 2 * degree and split >= 2 / blowup_c

    _, cover, blowup = scaled_coefficients(degree, split * degree)
    for name, constant, (a, b, c) in (('Z', cover_c, cover), ("Z'", blowup_c, blowup)):
        alpha = constant / degree
        maximum = (a * alpha**2 + b * alpha + c) / 32
        assert maximum < 0
        print(f'{name} tail certificate maximum at d = {degree}: {maximum}')


if __name__ == '__main__':
    check_arrangement()
    check_finite_range()
    check_real_boundary()
    check_tail()
