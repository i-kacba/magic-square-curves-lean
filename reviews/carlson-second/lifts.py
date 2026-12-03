"""Line intersections and smooth (2,2,2) models over the conics. Requires SymPy."""

from collections import Counter
from itertools import product

from sympy import Matrix, Poly, Rational, expand, factor, radsimp, sqrt, symbols


cells = [(i, j) for i, j in product(range(-1, 2), repeat=2)]


def check_line(line, is_cell):
    # Each nonzero restriction has one simple root. Group by its projective point.
    points = set()
    for i, j in cells:
        point = line.cross(Matrix([1, i, j]))
        if point.is_zero_matrix:
            assert is_cell
            continue
        pivot = next(v for v in point if v != 0)
        points.add(tuple(expand(radsimp(v/pivot)) for v in point))
    branches = len(points)
    # The disjoint nonempty incidence blocks partition all surviving cells;
    # their sum is the sole relation modulo the all-ones vector.
    rank = branches - 1
    degree = 2**rank
    components = 2**(8-int(is_cell)) // degree
    genus = 1 + Rational(degree*(branches-4), 4)
    return branches, rank, components, genus


def check_lines():
    lines = [Matrix([1, i, j]) for i, j in cells]
    lines += [Matrix([0, 1, 0]), Matrix([0, 0, 1])]
    lines += [Matrix([r*sqrt(3), 1, sign]) for r, sign in product((-1, 1), repeat=2)]
    counts = Counter(check_line(line, n < 9) for n, line in enumerate(lines))
    assert counts == {
        (3, 2, 64, 0): 2, (7, 6, 4, 49): 4, (6, 5, 4, 17): 4,
        (5, 4, 8, 5): 4, (4, 3, 16, 1): 1,
    }
    for data, n in sorted(counts.items()):
        print(f"{n} line(s): (branch points, rank, components, genus) = {data}")


def check_conics():
    s, t = symbols("s t")
    e, a = 2*(s**2 + 3*t**2), s**2 + 6*s*t - 3*t**2
    for sign in (-1, 1):
        b = sign * 2*(s**2 - 3*t**2)
        assert expand(4*(a**2 - sign*a*b + b**2) - 3*e**2) == 0
        # A basis of binary quadratics induces the Veronese isomorphism onto the conic.
        monomials = (s**2, s*t, t**2)
        assert Matrix([[Poly(v, s, t).coeff_monomial(m) for m in monomials]
                       for v in (e, a, b)]).det() != 0
        simple = {}
        tangent = []
        for i, j in cells:
            q = Poly(e+i*a+j*b, s, t)
            a0, a1, a2 = (q.coeff_monomial(m) for m in monomials)
            if a1**2 == 4*a0*a2:
                assert not q.is_zero
                tangent.append((i, j))
            else:
                assert a0 != 0  # t=0 is not a root of these three quadratics.
                simple[i, j] = q.as_expr()
        assert len(tangent) == 6 and set(simple) == {(0, 0), (1, sign), (-1, -sign)}
        sextic = Poly(1, s)
        for q in simple.values():
            sextic *= Poly(q.subs(t, 1), s)
        assert sextic.degree() == 6 and sextic.gcd(sextic.diff()).degree() == 0
        print(f"conic sign {sign:+}: 6 square sections up to constants; other sections",
              [factor(q) for q in simple.values()])
    # Connected cover of degree 8. Adjunction for the smooth (2,2,2) in P^4.
    assert 8 * (2+2+2-5) == 2*5-2
    assert 2**8 // 8 == 32


if __name__ == "__main__":
    check_lines()
    check_conics()
