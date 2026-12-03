"""The normal form of the seven-square surface 7b from its degree-four seven-line
K3 quotient (PART2.md, section 3.3), and a census of the curves of bidegree
(1,1) in it.

Normal form.  In case 1 of sevenline_models.txt put P = -u, Q = -v.  The seven
cells of 7b (Bremner's coordinates) are, up to a common factor,
    m-S-D = P(2Q-1), m-D = 2Q-1, m = P(Q-1)+1, m+D = 2(P-1)(Q-1)+1,
    m+S-D = (2-P)(2Q-1), m+S = Q(2-P), m+S+D = 2-P,
so a board of type 7b with seven square cells is the same as a rational point
with  P, Q, 2-P, 2Q-1, F1 = P(Q-1)+1, F2 = 2(P-1)(Q-1)+1  all squares (the
common factor is then a square).  Bremner's square: P = (289/205)^2,
Q = (373/527)^2.  With P = p^2, Q = q^2 and the parametrisations of the conics
p^2 + t^2 = 2 and 2q^2 - t^2 = 1 through (1, 1),
    p(a) = (a^2 - 2a - 1)/(a^2 + 1),     q(b) = (b^2 - 2b + 2)/(b^2 - 2),
X_7b is birational to the bidouble cover of P^1_a x P^1_b given by sqrt(F1),
sqrt(F2), where F1, F2 are forms of bidegree (4, 4).

Census.  For every curve b = (k a + l)/(m a + n) with integer coefficients of
absolute value <= BOUND (bidegree (1,1)), compute the branch number of
Lemma 6 for the (Z/2)^2-cover: the number of points of P^1_a (with infinity)
at which F1 or F2 restricted has odd order.  b <= 4 means components of genus
<= 1 on X_7b.  Exact (python-flint factorisation over Q).

Run: python normal_form_7b.py [BOUND]      (default 8)
"""
import sys
from fractions import Fraction
from itertools import product
from math import gcd

import flint

BOUND = int(sys.argv[1]) if len(sys.argv) > 1 else 8
Z = flint.fmpz_poly


def bremner_check():
    P = Fraction(289, 205) ** 2
    Q = Fraction(373, 527) ** 2
    vals = [P, Q, 2 - P, 2 * Q - 1, P * (Q - 1) + 1, 2 * (P - 1) * (Q - 1) + 1]
    def issq(x):
        from math import isqrt
        return x >= 0 and isqrt(x.numerator) ** 2 == x.numerator and isqrt(x.denominator) ** 2 == x.denominator
    assert all(issq(x) for x in vals), vals
    # recover the board: cells up to a common factor
    cells = [P * (2 * Q - 1), 2 * Q - 1, P * (Q - 1) + 1, 2 * (P - 1) * (Q - 1) + 1,
             (2 - P) * (2 * Q - 1), Q * (2 - P), 2 - P]
    brem = [289 ** 2, 205 ** 2, 425 ** 2, 565 ** 2, 23 ** 2, 373 ** 2, 527 ** 2]
    ratios = {c / b for c, b in zip(cells, brem)}
    assert len(ratios) == 1, ratios
    return vals


# binary forms in (a0 : a1) as dicts: we work with polynomials in a and track the degree
def pform(num, den_deg):
    return num


def F_forms(k, l, m, n):
    """F1, F2 restricted to b = (k a + l)/(m a + n), as polynomials in a of formal degree 8."""
    a = Z([0, 1])
    # p = (a^2 - 2a - 1)/(a^2 + 1): numerator pn, denominator pd (degree 2 forms)
    pn, pd = a * a - 2 * a - 1, a * a + 1
    # b = bn/bd with bn = k a + l, bd = m a + n (degree 1 forms)
    bn, bd = k * a + l, m * a + n
    # q = (b^2 - 2 b + 2)/(b^2 - 2) -> homogenised in (bn, bd): (bn^2 - 2 bn bd + 2 bd^2)/(bn^2 - 2 bd^2)
    qn, qd = bn * bn - 2 * bn * bd + 2 * bd * bd, bn * bn - 2 * bd * bd
    P, Pd = pn * pn, pd * pd          # P = P/Pd, degree 4 forms
    Q, Qd = qn * qn, qd * qd          # degree 4 forms
    # F1 = P(Q-1)+1 = (P (Q - Qd) + Pd Qd) / (Pd Qd)
    F1 = P * (Q - Qd) + Pd * Qd
    # F2 = 2(P-1)(Q-1)+1 = (2 (P - Pd)(Q - Qd) + Pd Qd) / (Pd Qd)
    F2 = 2 * (P - Pd) * (Q - Qd) + Pd * Qd
    return F1, F2   # forms of degree 8 in (a : 1); the common denominator Pd Qd is a square


DEGENERATE = [(1, i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)] + \
    [(0, 1, 0), (0, 0, 1), (0, 1, -1), (0, 1, 1), (0, 1, -2), (0, 1, 2), (0, 2, -1), (0, 2, 1)]


def plane_forms(k, l, m, n):
    """(m, S, D) along the curve, as polynomials in a (case 1 coordinates, Bremner's cells)."""
    a = Z([0, 1])
    pn, pd = a * a - 2 * a - 1, a * a + 1
    bn, bd = k * a + l, m * a + n
    qn, qd = bn * bn - 2 * bn * bd + 2 * bd * bd, bn * bn - 2 * bd * bd
    Pn, Pd, Qn, Qd = pn * pn, pd * pd, qn * qn, qd * qd
    # u = -P = -Pn/Pd, v = -Q;  l1 ~ Pd*(m-S-D) - Pn*(m-D),  l2 ~ Qd*(m+S) - Qn*(m+S+D)
    a1, a2, b1, b2 = (1, -1, -1), (1, 0, -1), (1, 1, 0), (1, 1, 1)
    l1 = [Pd * x - Pn * y for x, y in zip(a1, a2)]
    l2 = [Qd * x - Qn * y for x, y in zip(b1, b2)]
    pt = [l1[1] * l2[2] - l1[2] * l2[1], l1[2] * l2[0] - l1[0] * l2[2], l1[0] * l2[1] - l1[1] * l2[0]]
    return pt


def degenerate(key):
    pt = plane_forms(*key)
    return any(c0 * pt[0] + c1 * pt[1] + c2 * pt[2] == 0 for c0, c1, c2 in DEGENERATE)


def odd_roots(f, formal_deg):
    """List of (irreducible factor, degree) with odd multiplicity, plus 'inf' if odd at infinity."""
    if f == 0:
        return None
    c, facs = f.factor()
    out = set()
    for g, e in facs:
        if e % 2:
            out.add(tuple(int(x) for x in g.coeffs()))
    if (formal_deg - f.degree()) % 2:
        out.add('inf')
    return out


def branch_number(F1, F2):
    o1, o2 = odd_roots(F1, 8), odd_roots(F2, 8)
    if o1 is None or o2 is None:
        return None
    pts = o1 | o2
    return sum(1 if p == 'inf' else len(p) - 1 for p in pts)


def main():
    vals = bremner_check()
    print('Bremner check OK: P, Q, 2-P, 2Q-1, F1, F2 =', [str(v) for v in vals])
    seen = set()
    hist = {}
    hits = []
    rng = range(-BOUND, BOUND + 1)
    for k, l, m, n in product(rng, rng, rng, rng):
        if k * n - l * m == 0:
            continue
        g = gcd(gcd(k, l), gcd(m, n))
        key = (k // g, l // g, m // g, n // g)
        neg = tuple(-x for x in key)
        key = max(key, neg)
        if key in seen:
            continue
        seen.add(key)
        F1, F2 = F_forms(*key)
        bnum = branch_number(F1, F2)
        if bnum is None:
            continue
        hist[bnum] = hist.get(bnum, 0) + 1
        if bnum <= 4:
            deg = degenerate(key)
            hits.append((key, bnum, deg))
            print('HIT', key, 'b =', bnum, 'degenerate =', deg, flush=True)
    print('curves:', len(seen), 'histogram of b:', sorted(hist.items()))
    print('hits:', len(hits), ' non-degenerate:', sum(1 for h in hits if not h[2]))


if __name__ == '__main__':
    main()


# ---------------------------------------------------------------- analysis of hits
def plane_point_forms(key):
    """(m, S, D) as polynomials in a along the (1,1)-curve key (case 1 coordinates)."""
    import sympy as sp
    a = sp.symbols('a')
    k, l, m_, n = key
    p = (a**2 - 2*a - 1) / (a**2 + 1)
    bb = (k*a + l) / (m_*a + n)
    q = (bb**2 - 2*bb + 2) / (bb**2 - 2)
    P, Q = p**2, q**2
    u, v = -P, -Q
    vec = lambda c: sp.Matrix([1, c[0], c[1]])
    l1 = vec((-1, -1)) + u * vec((0, -1))
    l2 = vec((1, 0)) + v * vec((1, 1))
    pt = l1.cross(l2)
    pt = [sp.together(x) for x in pt]
    den = sp.lcm([sp.fraction(x)[1] for x in pt])
    pt = [sp.factor(sp.cancel(x * den)) for x in pt]
    g = sp.gcd(sp.gcd(pt[0], pt[1]), pt[2])
    pt = [sp.factor(sp.cancel(x / g)) for x in pt]
    return a, pt


def analyse(key):
    import sympy as sp
    a, (m, S, D) = plane_point_forms(key)
    cells = {(i, j): sp.expand(m + i * S + j * D) for i in (-1, 0, 1) for j in (-1, 0, 1)}
    degenerate = any(c == 0 for c in cells.values()) or any(
        sp.expand(cells[x] - cells[y]) == 0 for x in cells for y in cells if x < y)
    # degree of the plane image: degree of the parametrisation / degree of the map
    degs = max(sp.Poly(x, a).degree() for x in (m, S, D))
    F1, F2 = F_forms(*key)
    sf = []
    for F in (F1, F2):
        c, facs = F.factor()
        odd = [g for g, e in facs if e % 2]
        oddprod = Z([1])
        for g in odd:
            oddprod *= g
        sf.append((int(c) if True else c, [list(map(int, g.coeffs())) for g in odd], 8 - F.degree()))
    return dict(degenerate=degenerate, param_degree=degs, m=str(m), S=str(S), D=str(D), F1=sf[0], F2=sf[1])


if __name__ == '__main__' and len(sys.argv) > 2 and sys.argv[2] == 'analyse':
    pass
