"""Genus of the curves on the nine-square surface over the leaves of the web of omega_3.

usage:  sage-python omega3_leaves.py       (exact; about a minute)

The non-linear leaves are the rational sextics (REPORT.md, 7.6)

    Gamma_lam :  x(t) = ( Y0^3 : -lam*Y1^3 : -(1-lam)*Y2^3 ),      lam not in {0, 1, infinity},

where (Y0 : Y1 : Y2)(t) parametrises the conic  Y0^2 = lam*Y1^2 + (1-lam)*Y2^2.  For each cell
c = (i, j) the form l_c(x(t)) = Y0^3 - i*lam*Y1^3 - j*(1-lam)*Y2^3 is a binary sextic f_c in the
parameter.  A point of the parameter line is ODD if some f_c vanishes there to odd order; with b
odd points and rank r of their parity vectors, every component of the preimage of Gamma_lam has
genus 1 + 2^(r-2) (b - 4) (Carlson, Lemma 6.1).  The script

 1. checks the parametrisation, that x(t) is an integral curve of the web of omega_3, and that it
    is the dual of the quartic Q_lam;
 2. shows b >= 5 for every lam outside {0, 1}: outside the zeros of the discriminants of the
    square-free parts of the eight sextics f_c (c != centre) the multiplicities are the generic
    ones and b is the generic value; for each of the finitely many remaining lam (roots of the
    irreducible factors of those discriminants and of the leading coefficients) it computes b
    exactly from square-free decompositions over the number field Q(lam);
 3. lists the lines that are integral curves (including vertical lines and the line at infinity).
"""
import json
import os

from sage.all import QQ, NumberField, PolynomialRing, gcd, lcm, prod

here = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(here, "..", "data", "explicit_forms.json")))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def forms(lam, t):
    """Y(t) on the conic (through the point (1:1:1)), and the nine sextics f_c(t)."""
    Y0 = (1 - lam) * t ** 2 + lam
    Y1 = (1 - lam) * t ** 2 - 2 * (1 - lam) * t - lam
    Y2 = -(1 - lam) * t ** 2 - 2 * lam * t + lam
    assert lam * Y1 ** 2 + (1 - lam) * Y2 ** 2 == Y0 ** 2
    x = (Y0 ** 3, -lam * Y1 ** 3, -(1 - lam) * Y2 ** 3)
    return (Y0, Y1, Y2), x, {c: x[0] + c[0] * x[1] + c[1] * x[2] for c in CELLS}


def odd_part(f):
    """Product of the irreducible factors of odd multiplicity (square-free), up to a unit."""
    out = f.parent().one()
    for g, e in f.squarefree_decomposition():
        if e % 2:
            out *= g
    return out


def count_odd(K, lamval, shift):
    """Number b of odd points on the projective parameter line, for lam = lamval in the field K.
    The parameter is moved by t -> 1/(t') + shift when needed so that infinity is not special."""
    S = PolynomialRing(K, "t")
    t = S.gen()
    Y, x, f = forms(lamval, t)
    # homogenise to binary sextics and move infinity away: substitute t = (shift*T + 1)/T
    T = t
    hom = {c: S(sum(f[c][k] * (shift * T + 1) ** k * T ** (6 - k) for k in range(7))) for c in CELLS}
    if any(h.degree() < 6 for h in hom.values()):
        return None
    odd = [odd_part(h) for h in hom.values()]
    return lcm(odd).degree(), {c: odd_part(hom[c]).degree() for c in CELLS}


if __name__ == "__main__":
    R = PolynomialRing(QQ, "lam")
    lam = R.gen()
    S = PolynomialRing(R, "t")
    t = S.gen()
    Y, x, f = forms(lam, t)
    # 1a. integral curve of the web of omega_3
    P6 = PolynomialRing(R, "x0,x1,x2,w0,w1,w2")
    g6 = P6.gens()
    P3 = sum(c * prod(g6[k] ** A[k] for k in range(3)) * prod(g6[3 + k] ** B[k] for k in range(3))
             for A, B, c in data["omega3_P"])
    dx = [xi.derivative() for xi in x]
    w = (x[1] * dx[2] - x[2] * dx[1], x[2] * dx[0] - x[0] * dx[2], x[0] * dx[1] - x[1] * dx[0])
    assert P3(*x, *w) == 0
    print("1. x(t) = (Y0^3 : -lam Y1^3 : -(1-lam) Y2^3) on the conic is an integral curve of the web of omega_3")
    # 1b. it is the dual of Q_lam: the tangent line of Q_lam at c(t) = (Y1 Y2 : Y0 Y2 : Y0 Y1) is x(t)
    c = (Y[1] * Y[2], Y[0] * Y[2], Y[0] * Y[1])
    Q = lambda c0, c1, c2: (1 - lam) * c0 ** 2 * c1 ** 2 - c1 ** 2 * c2 ** 2 + lam * c0 ** 2 * c2 ** 2  # noqa: E731
    assert Q(*c) == 0
    grad = (2 * c[0] * ((1 - lam) * c[1] ** 2 + lam * c[2] ** 2), 2 * c[1] * ((1 - lam) * c[0] ** 2 - c[2] ** 2),
            2 * c[2] * (lam * c[0] ** 2 - c[1] ** 2))
    common = 2 * Y[0] * Y[1] * Y[2]
    assert all(grad[k] == common * x[k] for k in range(3))
    print("   and x(t) is the tangent line of Q_lam at c(t) = (Y1 Y2 : Y0 Y2 : Y0 Y1)")
    # 2. odd points
    # radicals over Q(lam): the corner sextics have a double zero for every lam (the corner points
    # (1:+-1:+-1) lie on every Q_lam), so discriminants are taken of the square-free parts
    FS = PolynomialRing(R.fraction_field(), "t")
    special = set()
    generic_shape = {}
    for c in CELLS:
        if c == (0, 0):
            continue
        fc = FS(f[c])
        rad = fc // gcd(fc, fc.derivative())
        den_l = lcm([co.denominator() for co in rad.coefficients()])
        radp = S([R(co * den_l) for co in rad.list()])
        radp = radp // gcd(radp.coefficients())
        generic_shape[c] = sorted(e for _, e in fc.squarefree_decomposition() for _ in range(_.degree()))
        d = radp.discriminant()
        assert d != 0
        for g, e in d.factor():
            special.add(g)
        for g, e in R(radp.leading_coefficient()).factor():
            special.add(g)
    print("   generic multiplicities of the zeros of f_c:", generic_shape)
    lead = {c: f[c].leading_coefficient() for c in CELLS}
    for c, l in lead.items():
        for g, e in R(l).factor():
            special.add(g)
    special = sorted(g for g in special if g not in (lam, lam - 1))
    print("2. generic lam: pairwise gcds of the eight sextics f_c (c != centre):",
          {str(gcd(FS(f[a]), FS(f[b]))) for a in CELLS for b in CELLS if a < b and (0, 0) not in (a, b)})
    print("   special values of lam: roots of", len(special), "irreducible polynomials of degrees",
          sorted(g.degree() for g in special))
    worst = None
    for g in special:
        if g.degree() == 1:
            K, val = QQ, -g[0] / g[1]
        else:
            K = NumberField(g, "th")
            val = K.gen()
        for shift in (3, 5, 7, 11):
            res = count_odd(K, val, shift)
            if res is not None:
                break
        b, per = res
        if worst is None or b < worst[0]:
            worst = (b, str(g))
        flag = "  <-- b <= 4" if b <= 4 else ""
        print("   lam: %-70s b = %2d%s" % (str(g)[:70], b, flag))
        assert b >= 5, (g, per)
    # generic value as a control (lam = 2/7 is not special)
    assert all(g(QQ(2) / 7) != 0 for g in special)
    bgen, per = count_odd(QQ, QQ(2) / 7, 3)
    print("   control lam = 2/7: b =", bgen, " odd zeros per cell:", per)
    print("   RESULT: b >= %d > 4 for every lam outside {0, 1}: no component over a non-linear leaf has genus <= 1"
          % min(worst[0], bgen))
    # 3. vertical lines a = a0 and the line at infinity as integral curves
    S2 = PolynomialRing(QQ, "a0,b")
    a0, b = S2.gens()
    P6q = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
    q6 = P6q.gens()
    P3q = sum(c * prod(q6[k] ** A[k] for k in range(3)) * prod(q6[3 + k] ** B[k] for k in range(3))
              for A, B, c in data["omega3_P"])
    vert = P3q(1, a0, b, a0, -1, 0)          # x = (1, a0, b), dx = (0, 0, 1): w = (a0, -1, 0)
    coeffs = [S2(vert.coefficient({b: k})) for k in range(vert.degree(b) + 1)]
    print("3. vertical lines a = a0 are integral curves iff a0 is a root of",
          gcd([PolynomialRing(QQ, "a0")(cf.subs({b: 0})) for cf in coeffs]).factor())
    S3 = PolynomialRing(QQ, "s")
    s = S3.gen()
    inf = P3q(0, 1, s, 1, 0, 0)              # x = (0, 1, s), dx = (0, 0, 1): w = (1, 0, 0)
    print("   the line at infinity x0 = 0:", "integral curve" if inf == 0 else "not an integral curve")
