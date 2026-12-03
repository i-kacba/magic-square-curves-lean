"""Rational points on the plane curves found by kummer_gauss.sage (REPORT.md, 4.1).

Each curve over Q is given by a birational parametrisation t -> (X, X') over Q.
At a rational point with seven non-zero cells all equal to lambda * square, every
product of an even number of cells is a rational square.  Map each cell to its
class in Q(t)^*/squares = (Q^*/Q^*2) x (square-free polynomials); if some even
product has trivial polynomial part but a non-square constant, there is no such
rational point (except where a cell vanishes or has a pole).  This is an exact
F_2-linear-algebra test (sympy factorisation over Q).

Run: python hits_obstruction.py
"""
from itertools import combinations

import sympy as sp

t = sp.symbols('t')


def R2(x):
    return (x**2 + 1)**2 / (4 * x * (x**2 - 1))


# (name, configuration type, X(t), X'(t)); types as in kummer_gauss.sage
CURVES = [
    ("line X + X' = 0", 'a', t, -t),
    ("line X + X' = 0", 'b', t, -t),
    ("conic X X' = 1", 'c', t, 1 / t),
    ("conic X X' = -1", 'd', t, -1 / t),
    ("conic X X' - X + X' + 1 = 0", 'a', t, (t - 1) / (t + 1)),
    ("quartic Gamma_A2: X' = -R2(X)", 'b', t, -R2(t)),
    ("quintic X (X'^2+1)^2 = 4 X'(X'^2-1)", 'b', 1 / R2(t), t),
]
SEVENTH = {'a': lambda X, Xp: 2 * X - Xp - 1, 'b': lambda X, Xp: 2 * X - Xp,
           'c': lambda X, Xp: (X + Xp) / 2 - 1, 'd': lambda X, Xp: (X + Xp) / 2}


def squarefree_class(f):
    """(constant mod squares as a squarefree integer, frozenset of odd monic factors)."""
    f = sp.cancel(sp.together(f))
    n, d = sp.fraction(f)
    const = sp.Rational(1)
    odd = set()
    for poly, sign in ((n, 1), (d, -1)):
        P = sp.Poly(poly, t)
        c, facs = P.factor_list()
        const *= sp.Rational(c) if sign == 1 else 1 / sp.Rational(c)
        for q, e in facs:
            lc = q.LC()
            const *= sp.Rational(lc)**(e * sign)
            if e % 2:
                odd.add(sp.Poly(q.as_expr() / lc, t).as_expr())
    # squarefree part of the rational constant
    num, den = sp.fraction(const)
    sq = sp.Integer(num) * sp.Integer(den)
    sign = -1 if sq < 0 else 1
    sq = abs(sq)
    core = 1
    for p, e in sp.factorint(sq).items():
        if e % 2:
            core *= p
    return sign * core, frozenset(odd)


def obstruction(cells):
    classes = [squarefree_class(c) for c in cells]
    factors = sorted({q for _, odd in classes for q in odd}, key=str)
    n = len(cells)
    for size in range(2, n + 1, 2):
        for T in combinations(range(n), size):
            odd = set()
            for k in T:
                odd ^= set(classes[k][1])
            if odd:
                continue
            c = 1
            for k in T:
                c *= classes[k][0]
            core = 1
            for p, e in sp.factorint(abs(c)).items():
                if e % 2:
                    core *= p
            core *= (-1 if c < 0 else 1)
            if core != 1:
                return T, core
    return None


if __name__ == '__main__':
    names = ['X-1', 'X', 'X+1', "X'-1", "X'", "X'+1", 'seventh']
    for name, typ, X, Xp in CURVES:
        cells = [X - 1, X, X + 1, Xp - 1, Xp, Xp + 1, SEVENTH[typ](X, Xp)]
        res = obstruction(cells)
        if res:
            T, c = res
            print(f"{name} (type {typ}): obstruction, product of {[names[k] for k in T]} = {c} * square")
        else:
            print(f"{name} (type {typ}): NO constant-class obstruction")
