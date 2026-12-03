"""Exact checks for the two-axis conic, field and residual-rectangle lists."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, isqrt
from pathlib import Path

from sympy import Matrix, Poly, cancel, fraction, symbols, sympify


I = (-1, 0, 1)
CELLS = tuple(product(I, repeat=2))
M, S, D = symbols("m S D")
VARS = (M, S, D)
SOURCE = Path(__file__).resolve().parents[2] / "prior" / "squares" / "conic-lists.txt"


def conic_key(expression):
    poly = Poly(expression, *VARS).clear_denoms()[1].primitive()[1]
    if poly.LC() < 0:
        poly = -poly
    return tuple(poly.coeff_monomial(m) for m in (M*M, M*S, M*D, S*S, S*D, D*D))


def conic_matrix(key):
    a, b, c, d, e, f = key
    return Matrix([[2*a, b, c], [b, 2*d, e], [c, e, 2*f]])


def conic_expression(key):
    return sum(c*m for c, m in zip(key, (M*M, M*S, M*D, S*S, S*D, D*D)))


def tangencies(key):
    dual = conic_matrix(key).adjugate()
    out = []
    for i, j in CELLS:
        line = Matrix([1, i, j])
        if (line.T * dual * line)[0] == 0:
            out.append((i, j))
    return out


def normalized_slice(expression):
    """Produce a rational bracket for an admissible real point."""
    for t in (Fraction(1, 4), Fraction(2, 3), Fraction(3, 4), Fraction(4, 3), Fraction(3, 2), 3, 4):
        lo = expression.subs({M: 1+t, S: t, D: 1})
        hi = expression.subs({M: 101+t, S: t, D: 1})
        if lo*hi < 0:
            return t, (1+t, 101+t)
    return None


def independent_conics():
    rows = {("row", i): (M+i*S)/D for i in I}
    columns = {("column", j): (M+j*D)/S for j in I}
    abscissae = rows | columns
    out = {}
    for (first, x), (second, y) in combinations(abscissae.items(), 2):
        for relation in (y-x, (x-1)*(y-1)-2):
            numerator = fraction(cancel(relation))[0]
            if Poly(numerator, *VARS).total_degree() != 2:
                continue
            key = conic_key(numerator)
            if conic_matrix(key).det() == 0:
                continue
            witness = normalized_slice(numerator)
            if witness is None:
                assert first[0] == "row" and second[0] == "column"
                p, q = 1+first[1], 1+second[1]
                assert p*q >= 2
                # The mixed product already has value pq at the chamber
                # boundary, and increases strictly with r for every t > 0.
                # Its equality equation is reducible in the equal-index case.
                continue
            assert key not in out, (first, second, key)
            out[key] = (first, second, witness)
    return out


def close_under_board(conics):
    out = set()
    for key in conics:
        polynomial = conic_expression(key)
        for swap, s, d in product((False, True), (1, -1), (1, -1)):
            a, b = (D, S) if swap else (S, D)
            out.add(conic_key(polynomial.subs({S: s*a, D: d*b}, simultaneous=True)))
    return out


def compare_conics():
    conics = independent_conics()
    symbols_by_name = dict(zip(("m", "S", "D"), VARS))
    old = {}
    tangents = set()
    for line in SOURCE.read_text().splitlines():
        if line.startswith("  P "):
            left, right = line[4:].split(" tangencies ", 1)
            name, polynomial = left.split(maxsplit=1)
            key = conic_key(sympify(polynomial, locals=symbols_by_name))
            assert len(tangencies(key)) == int(right.split()[0])
            old[key] = name
        if line.startswith("  T "):
            polynomial, _ = line[4:].split(" tangencies ", 1)
            tangents.add(conic_key(sympify(polynomial, locals=symbols_by_name)))
    assert old.keys() == conics.keys() and len(old) == 18
    for key in sorted(conics, key=old.get):
        print(old[key], key, "pair and real bracket", conics[key], "tangencies", tangencies(key))
    closure = close_under_board(conics)
    census = Counter(len(tangencies(key)) for key in closure)
    assert len(closure) == 48 and max(census) == 2
    assert not closure.intersection(tangents)
    print("Board closure tangency census:", sorted(census.items()))


def field_masks():
    # Divisor parity coordinates: the nine cell lines, S=0, D=0.
    row_mask = [sum(1 << n for n, (k, _) in enumerate(CELLS) if k == i) | (1 << 10) for i in I]
    col_mask = [sum(1 << n for n, (_, l) in enumerate(CELLS) if l == j) | (1 << 9) for j in I]
    mark_space = {0}
    for mask in row_mask+col_mask:
        mark_space |= {v ^ mask for v in mark_space}
    root_space = {v for v in range(1 << 9) if v.bit_count() % 2 == 0}
    intersection = root_space & mark_space
    combined = {v ^ w for v, w in product(root_space, mark_space)}
    assert tuple(map(len, (root_space, mark_space, intersection, combined))) == (256, 64, 16, 1024)
    print("Root, two-axis, intersection, compositum degrees: 256, 64, 16, 1024")


def cross(a, b):
    x, y, z = a
    s, t, u = b
    return y*u-z*t, z*s-x*u, x*t-y*s


def residual_checks():
    rows = []
    for i, j in CELLS:
        k, l = [g for g in I if g != i]
        u, v = [g for g in I if g != j]
        pair = []
        for e, h in ((u, v), (v, u)):
            m, s, d = cross((1, k, e), (1, l, h))
            assert s*d != 0
            pair.append((Fraction(m+i*s, d), Fraction(m+j*d, s)))
        rows.append(pair)
        print("Residual diagonals", (i, j), *(tuple(map(str, values)) for values in pair))
    assert rows == [[(1, 1), (-2, -2)], [(3, Fraction(-1, 2)), (-3, Fraction(-1, 2))],
                    [(2, -2), (-1, 1)], [(Fraction(-1, 2), 3), (Fraction(-1, 2), -3)],
                    [(0, 0), (0, 0)], [(Fraction(1, 2), -3), (Fraction(1, 2), 3)],
                    [(-2, 2), (1, -1)], [(-3, Fraction(1, 2)), (3, Fraction(1, 2))],
                    [(-1, -1), (2, 2)]]
    nonbranch = {z for pair in rows for x, y in pair for z in (x, y)} - set(I)
    assert nonbranch == {Fraction(1, 2), Fraction(-1, 2), 2, -2, 3, -3}
    for z in nonbranch:
        radicand = z*(z*z-1)
        twist = 6 if radicand > 0 else -6
        q = radicand/twist
        assert isqrt(q.numerator)**2 == q.numerator and isqrt(q.denominator)**2 == q.denominator
        assert twist*(z*z+1)**2/(4*radicand) == Fraction(25, 4)
    for a, b, c, d in product((0, 1), repeat=4):
        sums = a ^ b, c ^ d, a ^ c, b ^ d
        if len(set(sums)) == 1:
            assert a == d and b == c
        assert sum(sums) % 2 == 0


def auxiliary_checks():
    affine = [p for p in permutations(I) if p[0]+p[2] == 2*p[1]]
    assert set(affine) == {I, I[::-1]}
    ratios = {}
    for missing in I:
        a, b = [v for v in I if v != missing]
        ratios[missing] = Fraction((missing-a)*(missing-b), 1) / Fraction((a-b)**2, 4)
    assert ratios == {-1: 8, 0: -1, 1: 8}
    assert [(a, b) for a, b in product(I, repeat=2) if ratios[a]*ratios[b] == 1] == [(0, 0)]
    norms = {a*a+b*b for a, b in product(range(-2, 3), repeat=2)}
    assert 3 not in norms
    assert all((a-b) % 2 == 0 for a, b in product(range(-2, 3), repeat=2) if a*a+b*b == 2)


if __name__ == "__main__":
    compare_conics()
    field_masks()
    residual_checks()
    auxiliary_checks()
