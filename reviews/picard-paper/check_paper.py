"""Independent finite checks for the Picard-number preprint. Run with Sage Python."""

from itertools import combinations, product
from math import comb

from sage.all import GF, QQ, ZZ, PolynomialRing, matrix, vector


BOARD = frozenset(product((-1, 0, 1), repeat=2))
RELEASED_6 = [
    [(-1, -1), (-1, 0), (0, -1)], [(-1, -1), (-1, 0), (1, 0)],
    [(-1, 0), (0, -1), (0, 1)], [(-1, -1), (-1, 0), (-1, 1)],
    [(-1, -1), (-1, 0), (0, 0)], [(-1, -1), (-1, 0), (0, 1)],
    [(-1, -1), (-1, 0), (1, -1)], [(-1, -1), (-1, 0), (1, 1)],
    [(-1, -1), (-1, 1), (1, -1)], [(-1, 0), (0, -1), (0, 0)],
    [(-1, 0), (0, 0), (1, 0)], [(-1, -1), (-1, 1), (0, 0)],
    [(-1, -1), (-1, 1), (1, 0)], [(-1, -1), (0, 0), (0, 1)],
    [(-1, -1), (0, 1), (1, 0)], [(-1, -1), (0, 0), (1, 1)],
]
RELEASED_7 = [
    [(-1, 0), (1, 0)], [(-1, -1), (-1, 0)], [(-1, 0), (0, -1)],
    [(-1, -1), (-1, 1)], [(-1, -1), (0, 1)], [(-1, -1), (1, 1)],
    [(-1, 0), (0, 0)], [(-1, -1), (0, 0)],
]
RELEASED_8 = [[(-1, 0)], [(-1, -1)], [(0, 0)]]
RHO_6 = [20, 19, 20, 20, 18, 19, 18, 19, 19, 19, 20, 19, 19, 18, 20, 20]
T_8 = [9, 10, 8]
TABLE_1 = [
    (5, 6, 40, 18, 0, 60), (4, 9, 32, 21, 0, 57), (4, 9, 32, 17, 0, 61),
    (3, 12, 24, 22, 0, 56), (3, 12, 24, 22, 0, 56), (3, 12, 24, 20, 0, 58),
    (3, 12, 24, 24, 0, 54), (2, 15, 16, 24, 0, 54),
    (6, 10, 96, 81, 9, 164), (5, 13, 80, 87, 10, 157), (4, 16, 64, 96, 8, 150),
    (8, 12, 256, 256, 84, 426),
]
# Table 4. Each line is a covector, followed by its stated square class.
SPLIT_LINES = [
    [((3, 1, 1), -2)], [], [((0, 1, 0), 1)], [((0, 1, 0), 1), ((2, 1, 0), -1)],
    [], [((0, 1, 0), 1)], [], [((0, 1, 0), 1)], [((0, 1, 1), 1)], [((3, 1, 1), -2)],
    [((0, 0, 1), 1), ((1, 0, 0), -1)], [((0, 1, 0), 1), ((2, 1, 0), -3)],
    [((0, 1, 0), 1), ((2, 1, 0), 3)], [((0, 1, 0), 1)],
    [((0, 0, 1), 1), ((0, 1, 0), 1), ((1, -1, -1), 2)],
    [((0, 0, 1), 1), ((0, 1, 0), 1), ((1, 0, 0), -1)],
]
TABLE_9 = [
    (0, 0, 6, 9, 33, 12, 0, 0), (0, 1, 4, 7, 32, 10, 2, 1),
    (0, 1, 8, 4, 32, 13, 1, 2), (0, 3, 1, 9, 32, 4, 5, 2),
    (0, 2, 4, 6, 30, 7, 4, 3), (0, 2, 0, 13, 36, 0, 7, 0),
    (0, 0, 2, 1, 31, 12, 4, 4), (0, 2, 0, 1, 30, 8, 9, 4),
]
TABLE_11 = [
    (0, 2, 15, 18, 86, 34, 5, 4), (0, 5, 7, 23, 86, 21, 11, 4),
    (0, 4, 4, 5, 82, 32, 15, 8), (0, 8, 28, 57, 222, 84, 19, 8),
]
CHARACTERS = (-6, -3, -2, -1, 1, 2, 3, 6)


def cell_form(cell):
    return vector(ZZ, (1, *cell))


def triples(cells):
    return [frozenset(t) for t in combinations(cells, 3)
            if matrix([cell_form(c) for c in t]).det() == 0]


def orbit(cells):
    for perm in ((0, 1), (1, 0)):
        for a, b in product((-1, 1), repeat=2):
            yield frozenset((a * c[perm[0]], b * c[perm[1]]) for c in cells)


def orbit_map(released):
    result = {}
    for index, deleted in enumerate(released):
        for cells in orbit(BOARD.difference(deleted)):
            assert result.setdefault(cells, index) == index
    assert len(result) == comb(9, 9 - len(released[0]))
    return result


def square_class(number):
    number = QQ(number)
    return ZZ(number.numerator() * number.denominator()).squarefree_part()


def rational_product_class(poly):
    factors = poly.factor()
    assert all(power % 2 == 0 for _, power in factors)
    return square_class(factors.unit())


def normalized(v):
    w = vector(QQ, v)
    return tuple(w / next(x for x in w if x))


def all_split_lines(cells):
    # A splitting line joins two double points and contains a third.
    # Count incidences directly instead of enumerating pair partitions.
    forms = [cell_form(c) for c in cells]
    points = {normalized(a.cross_product(b)) for a, b in combinations(forms, 2)}
    points = [vector(QQ, p) for p in points]
    doubles = [p for p in points if sum(a.dot_product(p) == 0 for a in forms) == 2]
    lines = {normalized(a.cross_product(b)) for a, b in combinations(doubles, 2)}
    branch = {normalized(a) for a in forms}
    candidates = [vector(QQ, line) for line in lines - branch]
    return {tuple(line) for line in candidates if sum(p.dot_product(line) == 0 for p in doubles) == 3}


def check_geometry():
    six, eight = orbit_map(RELEASED_6), orbit_map(RELEASED_8)
    orbit_map(RELEASED_7)
    reps6 = [BOARD.difference(c) for c in RELEASED_6]
    ring = PolynomialRing(QQ, 't')
    t = ring.gen()
    split_classes = []
    for idx, (cells, lines) in enumerate(zip(reps6, SPLIT_LINES)):
        listed = {normalized(line) for line, _ in lines}
        if idx == 14:
            listed.add(normalized((3, -1, -1)))
        if idx == 15:
            listed.add(normalized((0, 1, -1)))
        assert all_split_lines(cells) == listed
        classes = []
        for line, expected in lines:
            p, q = matrix(QQ, [line]).right_kernel().basis()
            restriction = ring.one()
            for cell in cells:
                form = cell_form(cell)
                restriction *= form.dot_product(p) + t * form.dot_product(q)
            assert rational_product_class(restriction) == expected
            classes.append(expected)
        if idx == 15:
            m, s, d = (t * (t + 2), t + 2, -t**2 + 2*t + 2)
            assert m*m - 2*m*s - 2*s*s + m*d + 2*s*d == 0
            poly = ring.one()
            for i, j in cells:
                poly *= m + i*s + j*d
            assert rational_product_class(poly) == 3
            classes.append(3)
        assert len(classes) == RHO_6[idx] - 16 - len(triples(cells))
        assert all(classes.count(c) <= 2 for c in classes)
        assert idx != 15 or classes.count(3) == 1
        split_classes.append(classes)

    for idx, released in enumerate(RELEASED_7 + RELEASED_8 + [[]]):
        cells = BOARD.difference(released)
        k, tri = len(cells), triples(cells)
        euler = 2 ** (k - 4) * (k*k - 9*k + 24)
        sum6 = sum(22 - RHO_6[six[frozenset(t)]] for t in combinations(cells, 6))
        sum8 = sum(T_8[eight[frozenset(t)]] for t in combinations(cells, 8))
        result = (len(tri), comb(k, 2) - 3*len(tri), 2**(k - 4)*len(tri),
                  sum6, sum8, euler - 2 - sum6 - sum8)
        assert result == TABLE_1[idx]
        invariant = [1] * (1 + len(tri))
        nodes = []
        for incident in tri:
            a, b, _ = sorted(incident)
            point = cell_form(a).cross_product(cell_form(b))
            others = cells.difference(incident)
            for size in range(2, len(others) + 1, 2):
                for subset in combinations(others, size):
                    value = ZZ(1)
                    for c in subset:
                        value *= cell_form(c).dot_product(point)
                    nodes.append(square_class(value))
        four_line = []
        for subset in combinations(cells, 4):
            if triples(subset):
                continue
            a, b, c, d = [cell_form(i) for i in subset]
            p, q = a.cross_product(b), c.cross_product(d)
            four_line.append(square_class((c*p)*(d*p)*(a*q)*(b*q)))
        six_line = []
        for subset in combinations(cells, 6):
            six_line.extend(split_classes[six[frozenset(subset)]])
        eight_line = []
        for subset in combinations(cells, 8):
            if eight[frozenset(subset)] == 2:
                eight_line.extend((1, -1, 3))
        pieces = (invariant, nodes, four_line, six_line, eight_line)
        counts = tuple(sum(piece.count(d) for piece in pieces) for d in CHARACTERS)
        assert sum(counts) == result[-1]
        if k == 7:
            assert counts == TABLE_9[idx]
        else:
            assert counts == TABLE_11[idx - 8]
            assert counts[3] > 0 and counts[5] > 0 and counts[6] > 0
            print('Table 11:', '8' + chr(97 + idx - 8) if k == 8 else '9a', counts)
            if idx == 10:
                for label, piece in zip(('invariant', 'node', 'four-line', 'six-line', 'eight-line'), pieces):
                    print('8c:', label, tuple(piece.count(d) for d in CHARACTERS))

    # Work in the dual plane: send each covector to a target grid covector.
    data = [
        ([[1, 2, 2], [0, 0, 2], [1, 0, 0]],
         [(0, 1, 0), (1, -1, 0), (0, 0, 1), (2, 1, -1), (-2, 1, -1), (1, 0, 0)], 6),
        ([[0, 1, -1], [0, 1, 1], [1, 0, 0]],
         [(0, 1, 0), (1, -1, 0), (1, 1, 0), (0, 0, 1), (2, 1, -1), (-2, 1, -1)], 11),
    ]
    for (rows, source, target), expected in zip(data, (16, 4)):
        transform = matrix(QQ, rows)
        assert transform.det() != 0
        image = [transform * vector(QQ, line) for line in source]
        assert {tuple((w / w[0])[1:]) for w in image} == reps6[target]
        factor = QQ(1)
        for w in image:
            factor *= w[0]
        assert factor == expected and square_class(-factor) == -1
        print('Lemma 6.5: determinant', transform.det(), 'target', '6' + chr(97 + target),
              'branch coefficient', -factor)

    ring = PolynomialRing(QQ, names=('m2', 's', 'd'))
    m2, s, d = ring.gens()
    octic = (m2 - s*s)*(m2 - d*d)*((m2 - s*s - d*d)**2 - 4*s*s*d*d)
    assert octic(0, s, d) == (s*d*(s + d)*(s - d))**2
    assert octic(s*s + d*d, s, d) == -4*(s*d)**4
    assert octic(s*s - 3*d*d, s, d) == 12*d**4*(s*s - 4*d*d)**2
    print('Tables 1, 4 (split classes) and 9 agree')
    print('Theorem 6.1: all three split identities on 8c agree')


def square_counts(field):
    counts = dict.fromkeys(field, -1)
    for y in field:
        value = y*y
        counts[value] += 1
    return counts


def plane_sum(field, cells):
    weights = square_counts(field)
    points = ((0, 0, 1), *((0, 1, d) for d in field))
    total = 0
    for m, s, d in points:
        value = field.one()
        for i, j in cells:
            value *= m + i*s + j*d
        total += weights[value]
    for s in field:
        partial = [1 + i*s for i, _ in cells]
        for d in field:
            value = field.one()
            for a, (_, j) in zip(partial, cells):
                value *= a + j*d
            total += weights[value]
    return total


def weierstrass_sum(field, name):
    weights = square_counts(field)
    values = tuple(field)
    a = 2 if name.startswith('8b') else 1
    total = 0
    for s in values:
        h = 1 - s*s if name.startswith('8c') else 1 - s
        aa, cc = h*(a + s)**2, h*(a - s)**2
        if name.endswith('+'):
            roots = (-h, -aa, -cc)
        else:
            roots = (aa*(a - s)**2, aa, cc)
        r1, r2, r3 = roots
        total += sum(weights[(x - r1)*(x - r2)*(x - r3)] for x in values)
    # All roots have degree less than 2 chi, except the two monic
    # degree-four roots for 8c E_+.
    if name == '8c+':
        return total + sum(weights[x*(x - 1)**2] for x in values)
    return total + sum(weights[x**3] for x in values)


def check_sums():
    plane_rows = [('6e', 5, [0, -60, 0]), ('6b', 7, [-9, -45, -57]), ('6n', 7, [3, -75, 531]),
                  ('6g', 11, [-12, -252, 1044]), ('6l', 11, [3, 317, -3669])]
    elliptic_rows = [('8a-', 7, [3, -107, 723]), ('8a-', 11, [-9, -3, 1791]),
                     ('8b-', 11, [2, -266, -2254]), ('8b+', 19, [12, 68])]
    for label, p, traces in plane_rows:
        cells = sorted(BOARD.difference(RELEASED_6[ord(label[1]) - ord('a')]))
        result = [plane_sum(GF(p**r, 'v'), cells) for r in range(1, len(traces) + 1)]
        assert result == traces, (label, p, result)
        print('Table 5:', label, p, result, flush=True)
    for label, p, traces in elliptic_rows:
        result = [weierstrass_sum(GF(p**r, 'v'), label) for r in range(1, len(traces) + 1)]
        assert result == traces, (label, p, result)
        print('Table 7:', label, p, result, flush=True)


def check_twist():
    for label, target in [('8a+', 6), ('8c+', 11)]:
        cells = sorted(BOARD.difference(RELEASED_6[target]))
        for p in (7, 11):
            traces = []
            for r in (1, 2, 3):
                field = GF(p**r, 'v')
                plane = plane_sum(field, cells)
                weierstrass = weierstrass_sum(field, label)
                assert weierstrass == square_counts(field)[-field.one()] * plane
                traces.append((plane, weierstrass))
            print('Lemma 6.5:', label, p, traces, flush=True)


def check_orbit_four():
    # Auel–Singer Table 2, rows of coefficients of the six squares.
    net = matrix(ZZ, [[2, 0, 0, -1, 0, -1],
                      [0, 1, 0, 1, -2, 0],
                      [0, 0, 2, 1, -2, -1]])
    computed = net.columns()
    printed = [vector(ZZ, c) for c in [(1, 0, 0), (0, 1, 0), (0, 0, 1),
                                      (1, 1, 0), (2, 1, 0), (4, 2, -1)]]

    def concurrence(lines, count):
        return sum(matrix(subset).rank() == 2 for subset in combinations(lines, count))

    assert concurrence(computed, 3) == 3 and concurrence(computed, 4) == 0
    assert concurrence(printed, 4) == 1
    print('Auel–Singer orbit 4: net determinant has three triple points and no quadruple point')
    print('Auel–Singer orbit 4: printed sextic has one quadruple point')


if __name__ == '__main__':
    check_geometry()
    check_orbit_four()
    check_sums()
    check_twist()
