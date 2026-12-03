"""Verify the quartic via the pencil on the dual plane. Requires SymPy."""

from itertools import combinations, product

from sympy import Matrix, Poly, Rational, diff, discriminant, expand, factor, symbols


def pencil(c):
    z, u, v = c
    return u * (u**2 - z**2), v * (v**2 - z**2)


def jacobian_vector(c):
    z, u, v = c
    return Matrix([-2 * z * u, 3 * u**2 - z**2, 0]).cross(
        Matrix([-2 * z * v, 0, 3 * v**2 - z**2])
    )


def wronskian(x, c):
    return x.dot(jacobian_vector(c)) / 3


def printed_numerator(x, c):
    e, a, b = x
    z, u, v = c
    return (
        e**2 * z**4 - a**2 * u**4 - b**2 * v**4
        - 3 * (a**2 + b**2) * u**2 * v**2
        - 4 * a * b * u * v * (u**2 + v**2) + 3 * e**2 * u**2 * v**2
    )


def normalise(point):
    return tuple(point / next(entry for entry in point if entry != 0))


def check_incidence():
    x = Matrix(symbols("e a b"))
    c = Matrix(symbols("z u v"))
    variables = (*x, *c)
    identity = Poly(3 * (printed_numerator(x, c) - x[0] * wronskian(x, c)), *variables)
    incidence = Poly(x.dot(c), *variables)
    quotient = identity.exquo(incidence)
    m, s, d = x
    z, p, q = c
    certificate = (2*m*z**3 + 3*m*z*(p**2 + q**2) - 6*(s*p*q**2 + d*q*p**2)
                   - 3*(p**2 + q**2)*(s*p + d*q))
    assert quotient == Poly(certificate, *variables)
    f, g = pencil(c)
    df = Matrix([diff(f, w) for w in c])
    dg = Matrix([diff(g, w) for w in c])
    assert (c.cross(jacobian_vector(c)) - 3 * (g * df - f * dg)).applyfunc(expand).is_zero_matrix
    assert wronskian(Matrix([1, 0, 0]), Matrix([0, -1, 1])) == 3


def check_regularity():
    cells = [Matrix([1, i, j]) for i, j in product(range(-1, 2), repeat=2)]
    crossings = {normalise(v.cross(w)) for v, w in combinations(cells, 2)}
    triples = [q for q in sorted(crossings) if sum(v.dot(Matrix(q)) == 0 for v in cells) == 3]
    assert len(crossings) == 20 and len(triples) == 8
    s, df, ds, h, k, dh, dk = symbols("s df ds h k dh dk")
    multiplicities = []
    for cell in cells:
        _, i, j = cell
        # f = e+i+j*s in the chart a=1. Evaluate on f=0, keeping df free.
        x = Matrix([-i - j*s, 1, s])
        dx = Matrix([df-j*ds, 0, ds])
        coeffs = Poly(wronskian(x, x.cross(dx)), df, ds)
        assert not coeffs.is_zero
        n = min(power_df for power_df, _ in coeffs.monoms())
        assert n >= 2
        multiplicities.append(n)
        if i == j == 0:
            assert expand(coeffs.coeff_monomial(df**3 * ds) - 2*s*(1-s**2)) == 0
    for point in triples:
        pivot = next(index for index, value in enumerate(point) if value != 0)
        others = [index for index in range(3) if index != pivot]
        x = Matrix(point)
        dx = Matrix.zeros(3, 1)
        x[others[0]] += h
        x[others[1]] += k
        dx[others[0]], dx[others[1]] = dh, dk
        coefficients = Poly(wronskian(x, x.cross(dx)), h, k, dh, dk)
        assert min(m[0]+m[1] for m in coefficients.monoms()) == 1
    print("9 lines: multiplicities of the tangent direction in the reduced numerator",
          multiplicities)
    print("8 triple points: reduced numerator has coefficient order 1 at each")


def check_web():
    a, p, u, t = symbols("a p u t")
    c = Matrix([u, -p, 1])
    x = Matrix([1, a, a*p-u])
    f, g = pencil(c)
    quartic = 2*a*p*u*(p**2-1) + (u**2-1)*(u**2-3*p**2)
    assert expand(wronskian(x, c) - quartic) == 0
    kappa = f/g
    assert (diff(kappa, p) + a*diff(kappa, u) + quartic/(u**2-1)**2).cancel() == 0
    # Integral lines have c × (grad(f) × grad(g)) = 0. Check both dual charts.
    C = Matrix([1, p, u])
    f0, g0 = pencil(C)
    collinear = C.cross(jacobian_vector(C))
    assert expand(collinear[1] - 3*g0*diff(f0, p)) == 0
    assert expand(collinear[2] + 3*f0*diff(g0, u)) == 0
    assert Poly(f0, p).gcd(Poly(diff(f0, p), p)).degree() == 0
    assert Poly(g0, u).gcd(Poly(diff(g0, u), u)).degree() == 0
    C = Matrix([0, p, u])
    assert C.cross(jacobian_vector(C)) == Matrix([0, 9*p**2*u**3, -9*p**3*u**2])
    print("integral lines: 9 base points, 4 affine critical points, 2 at infinity")
    # Projection of a pencil member onto (p:z) gives a binary quartic double cover.
    disc = factor(discriminant((p+t)*(p**3+t), p))
    assert expand(disc + 27*t**4*(t**2-1)**2) == 0
    print("dual cubic as double cover: discriminant", disc)
    for sign in (-1, 1):
        dual = Matrix([[-1, 0, 0], [0, 1, Rational(sign, 2)], [0, Rational(sign, 2), 1]])
        z, b, d = symbols("z b d")
        X = Matrix([z, b, d])
        assert expand(3 * X.dot(dual.inv()*X) - (4*(b**2-sign*b*d+d**2)-3*z**2)) == 0
    print("first integral identity and both dual conics verified")


if __name__ == "__main__":
    check_incidence()
    check_regularity()
    check_web()
