"""The family behind the quartic Omega (REPORT.md, section 6): exact identities and ranks.

Two complete grid lines through the centre, X = {c0 - v, c0, c0 + v} and Y = {c0 - w, c0, c0 + w}
(c0 = (0, 0)), and a quartic through P0 passing twice through each of their triple points:

    F_{c0} = P Q,   F_{c0 -+ v} = P l_{1,2}^2,   F_{c0 -+ w} = Q l_{3,4}^2,
    l_1^2 + l_2^2 = 2 Q,   l_3^2 + l_4^2 = 2 P            (l_k = x - a_k monic linear).

Any a_1, ..., a_4 give such a curve (two parameters after x -> a x + b): on the five cells of
X u Y it has B = 4, r = 2 and the genus-one lift z1^2 = P, z2^2 = Q with rational points over P0.
The symmetric members (a_2 = -a_1 = g, a_4 = -a_3 = h) are invariant under S -> -S and D -> -D:

    diagonals:   (m : S : D) = ((x^2+g^2)(x^2+h^2) : (g-h) x (x^2 - g h) : (g+h) x (x^2 + g h)),
    lift:        z1^2 = x^2 + h^2,  z2^2 = x^2 + g^2,   Jacobian  E_{g,h}: y^2 = X (X + g^2)(X + h^2).

Checks:
  1. the identities above, for symbolic g, h, and the two involutions x -> -x, x -> g h / x;
  2. on the symmetric family the cell m + D is self-reciprocal, so "m + D is a square" is the one
     condition (3g - h)(g - 3h) = 0: this is Omega (g = 3, h = 1), on configuration 7a;
  3. no member has m + S (resp. m +- S, m +- D for the row/column pair and a corner) of the shapes
     needed for the other configurations containing the two lines;
  4. ranks of E_{g,h} for small (g, h): positive rank is frequent, E_{3,1} has rank 0.

Run:  python search/origin/omega_family.py        (about a minute; writes omega_family.json)
"""
import json
import os
from math import gcd

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
x, g, h = sp.symbols('x g h')


def is_shape(F, gg, hh):
    """Is the monic quartic F (numbers gg, hh substituted) a square, or (x^2+gg^2) l^2, or (x^2+hh^2) l^2 ?"""
    F = sp.Poly(sp.expand(F.subs({g: gg, h: hh})), x)
    out = []
    for name, base in (('square', sp.Integer(1)), ('P', x ** 2 + gg ** 2), ('Q', x ** 2 + hh ** 2)):
        q, r = sp.div(F, sp.Poly(base, x))
        if r.is_zero:
            fl = sp.factor_list(q.as_expr())
            if all(e % 2 == 0 for _, e in fl[1]) and sp.sqrt(fl[0]).is_rational:
                out.append(name)
    return out


def main():
    res = {}
    # 1. diagonals
    m = (x ** 2 + g ** 2) * (x ** 2 + h ** 2)
    S = (g - h) * x * (x ** 2 - g * h)
    D = (g + h) * x * (x ** 2 + g * h)
    ident = {(1, 1): (x ** 2 + h ** 2) * (x + g) ** 2, (-1, -1): (x ** 2 + h ** 2) * (x - g) ** 2,
             (-1, 1): (x ** 2 + g ** 2) * (x + h) ** 2, (1, -1): (x ** 2 + g ** 2) * (x - h) ** 2,
             (0, 0): m}
    for c, val in ident.items():
        assert sp.expand(m + c[0] * S + c[1] * D - val) == 0, c
    sub = lambda e, y: sp.simplify(e.subs(x, y))
    assert sp.simplify(sub(m, -x) - m) == 0 and sp.simplify(sub(S, -x) + S) == 0 and sp.simplify(sub(D, -x) + D) == 0
    k = x ** 4 / (g * h) ** 2
    assert sp.simplify(sub(m, g * h / x) * k - m) == 0
    assert sp.simplify(sub(S, g * h / x) * k + S) == 0 and sp.simplify(sub(D, g * h / x) * k - D) == 0
    print('1. diagonal family: five cells as stated; x -> -x gives (m : -S : -D), x -> gh/x gives (m : -S : D)')

    # 2. m + D = x^2 * (y^2 + (g+h) y + g^2 + h^2 - 2gh), y = x + gh/x
    y = sp.symbols('y')
    quad = y ** 2 + (g + h) * y + (g - h) ** 2
    assert sp.simplify(sp.expand(m + D) - sp.expand(x ** 2 * quad.subs(y, x + g * h / x))) == 0
    disc = sp.factor(sp.discriminant(quad, y))
    print('2. m + D = x^2 q(x + gh/x), q = y^2 + (g+h) y + (g-h)^2; disc q =', disc)
    assert sp.expand(disc + (3 * g - h) * (g - 3 * h)) == 0
    assert sp.expand((m + D).subs({g: 3, h: 1}) - (x ** 2 + 2 * x + 3) ** 2) == 0
    res['square_condition'] = '(3g - h)(g - 3h) = 0'

    # 3. brute force over small (g, h): which extra cells have an admissible shape
    hits = []
    for gg in range(-12, 13):
        for hh in range(1, 13):
            if gg == 0 or abs(gg) == hh or gcd(gg, hh) != 1:
                continue
            for name, F in (('m+D', m + D), ('m-D', m - D), ('m+S', m + S), ('m-S', m - S)):
                sh = is_shape(F, gg, hh)
                if sh:
                    hits.append((gg, hh, name, sh))
    print('3. diagonal family, |g|, h <= 12 coprime: admissible extra cells:', hits)
    res['diagonal_hits'] = [list(map(str, t)) for t in hits]
    # row/column pair through the centre: m +- S = (x^2+h^2)(x +- g)^2, m +- D = (x^2+g^2)(x -+ h)^2
    m2 = (x ** 2 + g ** 2) * (x ** 2 + h ** 2)
    S2 = 2 * g * x * (x ** 2 + h ** 2)
    D2 = -2 * h * x * (x ** 2 + g ** 2)
    assert sp.expand(m2 + S2 - (x ** 2 + h ** 2) * (x + g) ** 2) == 0
    assert sp.expand(m2 + D2 - (x ** 2 + g ** 2) * (x - h) ** 2) == 0
    hits2 = []
    for gg in range(-12, 13):
        for hh in range(1, 13):
            if gg == 0 or gcd(gg, hh) != 1:
                continue
            for name, F in (('m+S+D', m2 + S2 + D2), ('m+S-D', m2 + S2 - D2),
                            ('m-S+D', m2 - S2 + D2), ('m-S-D', m2 - S2 - D2)):
                sh = is_shape(F, gg, hh)
                if sh:
                    hits2.append((gg, hh, name, sh))
    print('   row/column family: admissible corners:', hits2)
    res['row_column_hits'] = [list(map(str, t)) for t in hits2]

    # 4. ranks of E_{g,h}
    import cypari2
    pari = cypari2.Pari()
    ranks = []
    for gg in range(1, 13):
        for hh in range(1, gg):
            if gcd(gg, hh) != 1:
                continue
            E = pari.ellinit([0, gg * gg + hh * hh, 0, gg * gg * hh * hh, 0])
            r = pari.ellrank(E)
            ranks.append([gg, hh, int(pari.ellglobalred(E)[0]), int(r[0]), int(r[1])])
    pos = [t for t in ranks if t[3] >= 1]
    zero = [t for t in ranks if t[4] == 0]
    print('4. E_{g,h}, 1 <= h < g <= 12 coprime: %d curves, %d of rank >= 1 (proved), %d of rank 0 (proved)'
          % (len(ranks), len(pos), len(zero)))
    print('   E_{3,1}:', [t for t in ranks if t[:2] == [3, 1]], ' first of positive rank:', pos[:4])
    res['ranks'] = ranks
    with open(os.path.join(HERE, 'omega_family.json'), 'w') as fh:
        json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
