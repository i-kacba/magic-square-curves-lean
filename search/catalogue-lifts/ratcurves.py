"""Lifts of a rational plane curve (given by a parametrisation (m, S, D)(t, u) by binary forms over Q)
to the surface X_A of a cell set A, as an explicit (Z/2)^k-cover of P^1, its quotient curves, and
the determination of its rational points through genus-one quotients of rank 0.

Exact: SymPy for factorisation, PARI (cypari2) for ellrank, elltors, ellfromeqn.

Rational points.  Y(Q) maps to C(Q) for every quotient C : y^2 = kappa f(t, u).  If a genus-one
quotient C has Jacobian E of rank 0 (ellrank upper bound 0) and C(Q) is non-empty, then
#C(Q) = #E(Q)_tors (C is isomorphic to E over Q); a point search that finds that many points has
found all of C(Q), and the t-values of Y(Q) are among their t-values.  If C has no Q_2- or
Q_p-point (localsol.py), Y(Q) is empty.
"""
import itertools
import math
from fractions import Fraction

import cypari2
import sympy as sp

from localsol import locally_soluble

pari = cypari2.Pari()
pari.allocatemem(800 * 10**6, silent=True)
t, u = sp.symbols('t u')
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
BOARD = [[(1, 0), (-1, -1), (0, 1)], [(-1, 1), (0, 0), (1, -1)], [(0, -1), (1, 1), (-1, 0)]]


def mask(A):
    A = set(map(tuple, A))
    return '/'.join(''.join('X' if c in A else '.' for c in row) for row in BOARD)


def sqf(q):
    q = Fraction(q)
    return int(pari.core(q.numerator * q.denominator))


def factor_form(F):
    """(constant, [(irreducible primitive binary form with positive leading coefficient, multiplicity)])
    over Q, by PARI's factorisation of F(t, 1) (the power of u is the degree deficit)."""
    F = sp.expand(F)
    P = sp.Poly(F, t, u)
    d = P.total_degree()
    cf = [sp.Rational(P.coeff_monomial(t ** (d - k) * u ** k)) for k in range(d + 1)]
    while cf and cf[0] == 0:
        cf = cf[1:]
    deg_f = len(cf) - 1
    pol = pari('Pol([%s], x)' % ','.join(str(c) for c in cf))
    fa = pari.factor(pol)
    out = []
    prod_lc = sp.Integer(1)
    for k in range(len(fa[0])):
        g = fa[0][k]
        e = int(fa[1][k])
        gs = sp.sympify(str(g).replace('^', '**'), locals={'x': t})
        Pg = sp.Poly(gs, t)
        # primitive integer form, positive leading coefficient
        cont = sp.gcd_list([sp.Rational(c) for c in Pg.all_coeffs()]) if Pg.degree() > 0 else 1
        Pg = sp.Poly(sp.expand(gs / cont), t)
        if Pg.LC() < 0:
            Pg = -Pg
        dg = Pg.degree()
        hom = sp.expand(sum(c * t ** (dg - kk) * u ** kk for kk, c in enumerate(Pg.all_coeffs())))
        out.append((hom, e))
        prod_lc *= sp.Rational(Pg.LC()) ** e
    if d - deg_f:
        out.append((u, d - deg_f))
    c = sp.Rational(cf[0]) / prod_lc
    return c, out


def odd_part(F):
    c, fl = factor_form(F)
    odd = sp.Integer(1)
    for f, e in fl:
        if e % 2:
            odd *= f
    return sqf(c), sp.expand(odd)


def fdeg(F):
    F = sp.expand(F)
    return 0 if F.is_number else sp.Poly(F, t, u).total_degree()


def coeffs_of(F):
    P = sp.Poly(sp.expand(F), t, u)
    d = P.total_degree()
    return [int(P.coeff_monomial(t ** (d - k) * u ** k)) for k in range(d + 1)]


def lift(param, A, quotients=True):
    """Structure of the lift of the parametrised curve to X_A (A: list of cells, none vanishing)."""
    m, S, D = param
    A = [tuple(c) for c in A]
    L = {c: sp.expand(m + c[0] * S + c[1] * D) for c in A}
    if any(L[c] == 0 for c in A):
        return {'degenerate': 'a cell vanishes identically'}
    c0 = A[0]
    data = {c: odd_part(L[c] * L[c0]) for c in A if c != c0}
    places = {}
    for c in data:
        for f, e in factor_form(data[c][1])[1]:
            places[str(f)] = fdeg(f)
    keys = sorted(places)

    def vec(c):
        fs = {str(f) for f, e in factor_form(data[c][1])[1]}
        return sum(1 << n for n, k in enumerate(keys) if k in fs)

    basis, bvec = [], []
    for c in data:
        v = vec(c)
        span = {0}
        for w in bvec:
            span |= {s ^ w for s in span}
        if v not in span:
            basis.append(c)
            bvec.append(v)
    k = len(basis)
    supp = 0
    for c in data:
        supp |= vec(c)
    b = sum(places[keys[n]] for n in range(len(keys)) if supp >> n & 1)
    genus = 0 if k == 0 else (4 + 2 ** k * (b - 4)) // 4
    # relation constants (field of definition)
    kappas = []
    for c in data:
        if c in basis:
            continue
        v = vec(c)
        for co in itertools.product((0, 1), repeat=k):
            w = 0
            for a, bv in zip(co, bvec):
                if a:
                    w ^= bv
            if w == v:
                prod = L[c] * L[c0]
                for a, bb in zip(co, basis):
                    if a:
                        prod *= L[bb] * L[c0]
                kap, o = odd_part(prod)
                assert o == 1
                kappas.append(kap)
                break
    field_trivial = all(kp == 1 for kp in kappas)
    quots = []
    for co in (itertools.product((0, 1), repeat=k) if quotients else []):
        if not any(co):
            continue
        prod = sp.Integer(1)
        for a, bb in zip(co, basis):
            if a:
                prod *= L[bb] * L[c0]
        kap, o = odd_part(prod)
        dg = fdeg(o)
        quots.append({'subset': [bb for a, bb in zip(co, basis) if a], 'kappa': kap, 'odd': o,
                      'degree': dg, 'genus': dg // 2 - 1 if dg >= 2 else (-1 if dg == 0 else None)})
    return {'cells': A, 'mask': mask(A), 'c0': c0, 'basis': basis, 'k': k, 'b': b, 'genus': genus,
            'kappas': sorted(set(kappas)), 'field_trivial': field_trivial, 'L': L, 'quotients': quots}


def quartic_points(cf, bound):
    """Rational points of y^2 = f(t, u) (binary quartic, integer coefficients cf) with |t|, |u| <= bound,
    as a set of ((t, u), y) with (t : u) primitive, u >= 0 (u = 0 -> t = 1)."""
    pol = pari('Pol(%s, x)' % cf)       # f(x, 1)
    pts = set()
    for p in pari.hyperellratpoints(pol, bound):
        if len(p) == 2:
            xq = Fraction(str(p[0]))
            a, bb = xq.numerator, xq.denominator
            val = sum(c * a ** (4 - k) * bb ** k for k, c in enumerate(cf))
            r = math.isqrt(val)
            assert r * r == val
            pts.add(((a, bb), r))
            pts.add(((a, bb), -r))
    if cf[0] > 0 and math.isqrt(cf[0]) ** 2 == cf[0]:       # points at infinity u = 0
        r = math.isqrt(cf[0])
        pts.add(((1, 0), r))
        pts.add(((1, 0), -r))
    return pts


def genus_one_quotient(q, search_bound=10 ** 4):
    """Rank, torsion and the full point set (when rank 0) of a genus-one quotient."""
    f = q['kappa'] * q['odd']
    cf = coeffs_of(f)
    assert len(cf) == 5
    pol = pari('Pol(%s, x)' % cf)
    E = pari.ellinit(pari.ellfromeqn(pari('y^2 - (%s)' % pol)))
    Em = pari.ellminimalmodel(E)
    rk = pari.ellrank(Em)
    ntors = int(pari.elltors(Em)[0])
    res = {'equation': 'y^2 = %s' % sp.expand(f), 'rank_bounds': [int(rk[0]), int(rk[1])],
           'torsion_order': ntors, 'conductor': str(pari.ellglobalred(Em)[0])}
    if int(rk[1]) == 0:
        pts = quartic_points(cf, search_bound)
        res['points_found'] = len(pts)
        if not pts:
            res['local_2'] = locally_soluble(cf, 2)
            res['complete'] = res['local_2'] is False
            res['t_values'] = []
        else:
            res['complete'] = len(pts) == ntors
            res['t_values'] = sorted({tu for tu, y in pts})
    return res


def check_board(param, tu, A):
    """Exact board at the parameter (t : u): entries, squares on A, degeneracy."""
    a, bb = tu
    m, S, D = (int(sp.expand(F).subs({t: a, u: bb})) for F in param)
    g = math.gcd(math.gcd(m, S), D)
    if g:
        m, S, D = m // g, S // g, D // g
    vals = {c: m + c[0] * S + c[1] * D for c in CELLS}
    nonzero = all(v != 0 for v in vals.values())
    distinct = len(set(vals.values())) == 9
    classes = {c: (sqf(vals[c]) if vals[c] else 0) for c in CELLS}
    Aclasses = {classes[tuple(c)] for c in A}
    common = len(Aclasses) == 1 and 0 not in Aclasses
    lam = Aclasses.pop() if common else None
    n_sq = sum(1 for c in CELLS if common and classes[c] == lam)
    return {'mSD': (m, S, D), 'nonzero': nonzero, 'distinct': distinct,
            'A_common_square_class': lam if common else None,
            'cells_in_that_class': n_sq}


def search_lift(info, bound):
    """Parameters (t : u), |t|, u <= bound, primitive, at which all basis products are squares."""
    eqs = [coeffs_of(info['L'][c] * info['L'][info['c0']]) for c in info['basis']]
    filt = [(p, {(r * r) % p for r in range(p)}) for p in (64, 63, 65, 11, 17, 19, 23, 29, 31, 37, 41, 43)]
    found = []
    for bb in range(0, bound + 1):
        for a in range(-bound, bound + 1):
            if bb == 0 and a != 1:
                continue
            if math.gcd(a, bb) != 1:
                continue
            ok = True
            for cf in eqs:
                d = len(cf) - 1
                val = 0
                for kk, c in enumerate(cf):
                    val += c * a ** (d - kk) * bb ** kk
                for p, qr in filt:
                    if val % p not in qr:
                        ok = False
                        break
                if not ok:
                    break
                if val < 0 or math.isqrt(val) ** 2 != val:
                    ok = False
                    break
            if ok:
                found.append((a, bb))
    return found
