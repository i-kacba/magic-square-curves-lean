"""Case 5 of the degree-four seven-line K3 quotients of 7b in normal form
(PART2.md, section 3.4).

Case 5: M = m+S+D, P1 = (0:1:-1) (diagonal), P2 = (1:-1:0) (row i = 1).  With
P = -u = p^2, Q = -v = q^2 the conditions are P, Q, 2-P, 2-Q, P+Q-PQ,
PQ-P-3Q+4 squares; the K3 quotient is
    Y: r^2 = (1 - p^2) q^2 + p^2,   s^2 = (p^2 - 3) q^2 + 4 - p^2,
and X_7b = Y(sqrt(2 - p^2), sqrt(2 - q^2)).  Over K = Q(p), the fibre maps to
E: y^2 = T(aT + b)(cT + d) (a = 1-p^2, b = p^2, c = p^2-3, d = 4-p^2) and has the
section q = r = s = 1 over the degenerate line D = 0, with image R1 (T = 1).
Sections: q^2 = T(R), R in R1 + 2E(K).  A section lifts with
b = 2 + #(odd points of 2 - q(p)^2 away from p^2 = 2).
We check Bremner's square and compute the sections from R1, 3R1, 5R1 and
from R1 + 2G for the other points G found by a small search.
Run: python y7b_case5.py
"""
from fractions import Fraction as Fr
from itertools import product
from math import isqrt

import sympy as sp

p = sp.symbols('p')
a, b, c, d = 1 - p**2, p**2, p**2 - 3, 4 - p**2
# monic model: x = a c T, Y = a^2 c^2 y:  Y^2 = x (x + b c)(x + a d)
A2, A4 = sp.expand(b*c + a*d), sp.expand(b*c*a*d)


def issq(x):
    return x >= 0 and isqrt(x.numerator) ** 2 == x.numerator and isqrt(x.denominator) ** 2 == x.denominator


def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if sp.cancel(x1 - x2) == 0:
        if sp.cancel(y1 + y2) == 0:
            return None
        lam = (3 * x1**2 + 2 * A2 * x1 + A4) / (2 * y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = sp.cancel(lam**2 - A2 - x1 - x2)
    y3 = sp.cancel(-(y1 + lam * (x3 - x1)))
    return (x3, y3)


def report(R, name):
    T = sp.factor(sp.cancel(R[0] / (a * c)))
    num, den = sp.fraction(T)
    sq = all(e % 2 == 0 for f, e in sp.factor_list(num)[1] + sp.factor_list(den)[1])
    g = sp.factor(sp.cancel(2 - T))
    gn, gd = sp.fraction(g)
    odd = [f for f, e in sp.factor_list(gn)[1] + sp.factor_list(gd)[1] if e % 2]
    deg = sum(sp.Poly(f, p).degree() for f in odd if sp.simplify(f - (p**2 - 2)) != 0)
    inf = (sp.Poly(gd, p).degree() - sp.Poly(gn, p).degree()) % 2
    print(f"{name}: T = {T} (square: {sq}); odd factors of 2 - q^2: {odd}; b = 2 + {deg + inf}")


def main():
    # Bremner's square in case 5
    P, Q = Fr(17, 25) ** 2, Fr(23, 373) ** 2
    assert all(issq(v) for v in (P, Q, 2 - P, 2 - Q, P + Q - P * Q, P * Q - P - 3 * Q + 4))
    print("Bremner's square: P = (17/25)^2, Q = (23/373)^2 satisfies the case-5 normal form")
    R1 = (sp.expand(a * c), sp.expand(a * c))
    assert sp.expand(R1[1]**2 - (R1[0]**3 + A2 * R1[0]**2 + A4 * R1[0])) == 0
    twoR1 = add(R1, R1)
    R = R1
    report(R, 'R1')
    for k in (3, 5):
        R = add(R, twoR1)
        report(R, f'{k}R1')
    # small search for further K-points: x a polynomial of degree <= 4, |coeff| <= 2
    found = []
    for co in product(range(-2, 3), repeat=5):
        x = sum(cc * p**i for i, cc in enumerate(co))
        if x == 0:
            continue
        rhs = sp.expand(x**3 + A2 * x**2 + A4 * x)
        if rhs == 0:
            continue
        lc, facs = sp.factor_list(rhs)
        if all(e % 2 == 0 for _, e in facs) and sp.Rational(lc) > 0 and sp.sqrt(sp.Rational(lc)).is_rational:
            y = sp.sqrt(sp.Rational(lc)) * sp.prod([f**(e // 2) for f, e in facs])
            found.append((sp.expand(x), sp.expand(y)))
    print(f"points with polynomial x (deg <= 4, |coeff| <= 2): {len(found)}")
    for G in found:
        print("   x =", sp.factor(G[0]))
    for G in found:
        for sgn in (1, -1):
            Gs = (G[0], sgn * G[1])
            R = add(R1, add(Gs, Gs))
            if R is not None:
                report(R, f"R1 + 2G (x(G) = {sp.factor(G[0])}, sign {sgn})")


if __name__ == '__main__':
    main()
