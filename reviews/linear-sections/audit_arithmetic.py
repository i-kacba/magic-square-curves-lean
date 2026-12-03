"""Exact identities and rank bounds for the hourglass and one five-tangent family."""
import cypari2
import sympy as sp

from audit_charts import form, dot


def equal(a, b):
    assert sp.expand(a-b) == 0, (a, b)


def ranks(pari, coefficients, twists, expected):
    a2, a4 = coefficients
    results = []
    for d in twists:
        curve = pari.ellinit([0, d*a2, 0, d*d*a4, 0])
        rank = tuple(map(int, pari.ellrank(curve)[:2]))
        results.append(rank)
    assert results == [(r, r) for r in expected], results
    return results


def main():
    a, b, t, u, lam, mu = sp.symbols('a b t u lam mu')
    positions = ((1, 0), (-1, -1), (0, 1), (0, 0), (0, -1), (1, 1), (-1, 0))
    alpha = 1/sp.sqrt(3)
    m = sp.Rational(2, 3)*(a*a + a*b + b*b)
    mag = (m, a*a-m, (a+b)**2-m)
    for c, value in zip(positions, (a*a, b*b, (a+b)**2, m,
                                    (alpha*(a-b))**2, (alpha*(2*a+b))**2, (alpha*(a+2*b))**2)):
        equal(dot(form(c), mag), value)
    equal(4*(mag[1]**2 + mag[1]*mag[2] + mag[2]**2), 3*m*m)
    assert sp.Matrix([[sp.Poly(p, a, b).coeff_monomial(mon) for mon in (a*a, a*b, b*b)]
                      for p in mag]).det() != 0

    # In the quartic equations from Michaud-Rodgers §5.1 use b, c, d, e
    # as projective coordinates, with e = i*f. Then S = -2*m and D = c^2-d^2.
    x_b, x_c, x_d, x_e = sp.symbols('x_b x_c x_d x_e')
    val = (x_d**2, -2*x_d**2, x_c**2-x_d**2)
    coordinates = (-x_d**2, x_b**2, x_c**2, x_d**2, x_e**2, -x_e**2, 3*x_d**2)
    relations = [x_b**2-x_e**2-2*x_d**2, x_c**2+x_e**2-2*x_d**2]
    ideal = sp.groebner(relations, x_b, x_c, x_d, x_e)
    for c, value in zip(positions, coordinates):
        assert ideal.reduce(sp.expand(dot(form(c), val)-value))[1] == 0
    determinant = sp.prod((lam, mu, -2*(lam+mu), mu-lam))
    equal(determinant.subs(mu, 1), 2*lam*(lam**2-1))
    point = dict(zip((x_b, x_c, x_d, x_e), (1, sp.sqrt(3), 1, sp.I)))
    assert all(sp.expand(r.subs(point)) == 0 for r in relations)
    pari = cypari2.Pari()
    assert int(pari.ellglobalred(pari.ellinit([0, 0, 0, -4, 0]))[0]) == 64
    print('Michaud-Rodgers determinant and ranks:', ranks(pari, (0, -4), (1, -1, 3, -3), (0, 0, 1, 1)))

    # The canonical 7d family. Retained square roots are in the order below.
    m, s, d = (16*t*t + 9*u*u, -8*t*t + 9*u*u, 24*t*u)
    equal(-9*d*d-16*s*s+8*s*m+8*m*m, 0)
    tangent = {(-1, 0): 24*t*t, (0, -1): (4*t-3*u)**2, (0, 1): (4*t+3*u)**2,
               (1, -1): 2*(2*t-3*u)**2, (1, 1): 2*(2*t+3*u)**2}
    for c, value in tangent.items():
        equal(dot(form(c), (m, s, d)), value)
    f1 = m
    f2 = m+s
    equal(f2, 8*t*t+18*u*u)
    candidate = (16, -8, 0)
    cells = tuple(tangent) + ((0, 0), (1, 0))
    point = (2*sp.sqrt(6), 4, 4, 2*sp.sqrt(2), 2*sp.sqrt(2), 4, 2*sp.sqrt(2))
    assert [r*r for r in point] == [dot(form(c), candidate) for c in cells]
    determinant = lam*mu*(16*lam+8*mu)*(9*lam+18*mu)
    x = sp.Symbol('x')
    equal(144**2*determinant.subs({lam: x/144, mu: 1}), x**3+360*x*x+20736*x)
    print('7d determinant, point, and ranks:', candidate, ranks(pari, (360, 20736), (1, 2, 3, 6), (0, 0, 1, 0)))


if __name__ == '__main__':
    main()
