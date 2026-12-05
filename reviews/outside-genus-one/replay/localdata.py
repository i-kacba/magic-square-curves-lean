"""Replay of Theorem G1E: exact local lower bounds for ord_s Res_u(M_0, M_j) at the special points of a line (Lemmas R, E).

At a special point s of the line (affine s = n/d, or the point at infinity):
  content c_j = exact power of (x - s) (resp. xi = 1/x, x-degree read as DEGX) dividing M_j;
  centres  = common zeros in P^1 of the two fibre polynomials (coefficient of e^c_j of M_j, a binary form of
             degree DEGU in u), found here from an exact gcd over Q -- not taken from the outside project;
             at infinity the common zero u = c1 is also tried with the adapted curve t = u - c1 - c0 xi;
  at each centre the exact support of Mhat_0 and Mhat_j in local coordinates (e, t) and 2*covol of the Newton
  polyhedron of their union.
lambda_j(s) = DEGU (c_0 + c_j) + sum over centres of 2 covol.
"""
from fractions import Fraction as Fr

import flint

from minors import DEGU, DEGX

ET = flint.fmpz_mpoly_ctx.get(('e', 't'), 'lex')
EU = flint.fmpz_mpoly_ctx.get(('e', 'u'), 'lex')


def shift(uc, pt):
    """uc[i][a] = coeff of x^a u^i.  Returns T[i] = list of ints, coefficient of e^a u^i of
    d^DEGX * M((n + e)/d, u) (pt = Fraction n/d), or of xi^a u^i of xi^DEGX M(1/xi, u) (pt = 'inf')."""
    out = []
    for row in uc:
        if pt == 'inf':
            out.append(list(reversed(row)))
            continue
        n, d = pt.numerator, pt.denominator
        sc = [c * d ** (DEGX - a) for a, c in enumerate(row)]
        p = flint.fmpz_poly(sc)(flint.fmpz_poly([n, 1]))
        co = [int(c) for c in p.coeffs()]
        out.append(co + [0] * (DEGX + 1 - len(co)))
    return out


def content(T):
    c = None
    for row in T:
        for a, v in enumerate(row):
            if v:
                c = a if c is None else min(c, a)
                break
    return c


def fibre_poly(T, c):
    return flint.fmpz_poly([row[c] for row in T])


def common_centres(F0, F1):
    """Common zeros in P^1 of two binary forms of formal degree DEGU: rational roots of gcd, 'inf', and the
    degrees of any non-linear irreducible factors of the gcd over Q."""
    g = F0.gcd(F1)
    roots, other = [], []
    if g.degree() > 0:
        c, facs = g.factor()
        for f, m in facs:
            if f.degree() == 1:
                a0, a1 = [int(v) for v in f.coeffs()]
                roots.append((Fr(-a0, a1), m))
            else:
                other.append((f.degree(), m))
    if F0.degree() < DEGU and F1.degree() < DEGU:
        roots.append(('inf', min(DEGU - F0.degree(), DEGU - F1.degree())))
    return roots, other


def bmin_profile(T, c, centre, amax):
    """bmin[a] = lowest t-power with non-zero coefficient of e^a in Mhat = M / e^c at the centre (None if the
    column is zero), for a = 0..amax.  centre: Fraction u0, 'inf' (t = 1/u), or ('curve', l0, l1) (t = u - l0 - l1 e)."""
    out = []
    if isinstance(centre, tuple):
        _, l0, l1 = centre
        terms = {}
        for i, row in enumerate(T):
            for a in range(amax + 1):
                if c + a < len(row) and row[c + a]:
                    terms[(a, i)] = row[c + a]
        P = EU.from_dict(terms)
        e, t = ET.gens()
        Q = P.compose(e, l0 + l1 * e + t, ctx=ET)
        best = {}
        for (a, b), v in zip(Q.monoms(), Q.coeffs()):
            a, b = int(a), int(b)
            if a <= amax and v:
                best[a] = min(best.get(a, b), b)
        return [best.get(a) for a in range(amax + 1)]
    for a in range(amax + 1):
        col = [(row[c + a] if c + a < len(row) else 0) for row in T]
        if not any(col):
            out.append(None)
            continue
        if centre == 'inf':
            top = max(i for i, v in enumerate(col) if v)
            out.append(DEGU - top)
            continue
        q, r = centre.numerator, centre.denominator
        sc = [v * r ** (DEGU - i) for i, v in enumerate(col)]
        p = flint.fmpz_poly(sc)(flint.fmpz_poly([q, 1]))
        co = p.coeffs()
        out.append(next(b for b, v in enumerate(co) if v))
    return out


def newton(bm):
    """bm: list over a of min b (or None).  Lower convex hull from the t-axis to the e-axis; returns
    (2 covol, chain) or (None, None) if the polyhedron does not meet both axes."""
    if not bm or bm[0] is None:
        return None, None
    pts = []
    for a, b in enumerate(bm):
        if b is not None:
            pts.append((a, b))
            if b == 0:
                break
    if pts[-1][1] != 0:
        return None, None
    hull = []
    for P in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # drop hull[-1] if it is on or above the segment hull[-2] -> P
            if (x2 - x1) * (P[1] - y1) - (y2 - y1) * (P[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(P)
    two_covol = sum((x2 - x1) * (y1 + y2) for (x1, y1), (x2, y2) in zip(hull, hull[1:]))
    return two_covol, hull


def union(b0, b1):
    return [x if y is None else (y if x is None else min(x, y)) for x, y in zip(b0, b1)]


def point_bounds(UC, pt, c1, c0, pairs=((0, 1), (0, 2)), amax0=72):
    """UC: list of ucoeffs for M_0, M_1, M_2.  Returns a dict with contents, centres and lambda per pair."""
    T = [shift(uc, pt) for uc in UC]
    cont = [content(t) for t in T]
    res = {'contents': cont, 'pairs': {}}
    for (i, j) in pairs:
        F0, F1 = fibre_poly(T[i], cont[i]), fibre_poly(T[j], cont[j])
        roots, other = common_centres(F0, F1)
        items = []
        total = 0
        for r, mult in roots:
            centres = [r]
            if pt == 'inf' and r != 'inf' and r == Fr(c1):
                centres = [('curve', c1, c0), r]      # adapted coordinate first, plain centre for comparison
            best = None
            for cen in centres:
                amax = amax0
                while True:
                    bm = union(bmin_profile(T[i], cont[i], cen, amax), bmin_profile(T[j], cont[j], cen, amax))
                    tc, chain = newton(bm)
                    if tc is not None or amax > DEGX:
                        break
                    amax *= 2
                items.append({'centre': str(cen), 'fibre_mult': mult, 'two_covol': tc, 'chain': chain})
                if tc is not None and best is None:
                    best = tc
            total += best or 0
        lam = DEGU * (cont[i] + cont[j]) + total
        res['pairs']['%d%d' % (i, j)] = {'centres': items, 'nonlinear_gcd_factors': other, 'lambda': lam}
    return res


def line_bounds(UC, c1, c0, special):
    out = {}
    for name, s in special:
        out[name] = point_bounds(UC, s, c1, c0)
    out['infinity'] = point_bounds(UC, 'inf', c1, c0)
    return out
