"""Second, purely numerical implementation of the class of a lifted component (PART2 section 2.3).

Used for the census conics defined over quadratic fields, and as a cross-check of nslattice.class_of on curves
over Q.  Input: a parametrisation by three polynomials in t with complex coefficients (mpmath, 60 digits).
The parameter is first moved by a generic Moebius map, so that no special place is at infinity.  Places,
orders and multiplicities are found from the roots of the cell forms; every sign eps is checked to be within
1e-25 of +-1 and every cluster of roots is checked to be well separated.
"""
import itertools
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from campedelli import CELLS, mask, cells_of  # noqa: E402

mp.mp.dps = 60
TOL = mp.mpf(10) ** -25


def pmul(a, b):
    out = [mp.mpc(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def padd(a, b):
    n = max(len(a), len(b))
    a = [mp.mpc(0)] * (n - len(a)) + list(a)
    b = [mp.mpc(0)] * (n - len(b)) + list(b)
    return [x + y for x, y in zip(a, b)]


def pscale(a, s):
    return [x * s for x in a]


def peval(a, x):
    v = mp.mpc(0)
    for c in a:
        v = v * x + c
    return v


def moebius(F, e, abcd):
    """F_new(t) = (c t + d)^e F((a t + b)/(c t + d)) for coefficient lists (highest degree first)."""
    a, b, c, d = abcd
    out = []
    for f in F:
        coeffs = list(f)
        coeffs = [mp.mpc(0)] * (e + 1 - len(coeffs)) + coeffs
        res = [mp.mpc(0)]
        for k, ck in enumerate(coeffs):     # term ck * x^(e-k)
            deg = e - k
            term = [ck]
            for _ in range(deg):
                term = pmul(term, [a, b])
            for _ in range(e - deg):
                term = pmul(term, [c, d])
            res = padd(res, term)
        out.append(res)
    return out


def roots_with_mult(p):
    while len(p) > 1 and abs(p[0]) < TOL * max(abs(x) for x in p):
        p = p[1:]
    if len(p) <= 1:
        return []
    rts = mp.polyroots(p, maxsteps=500, extraprec=400)
    clusters = []
    for r in rts:
        for cl in clusters:
            if abs(cl[0] - r) < mp.mpf(10) ** -12:
                cl[1] += 1
                break
        else:
            clusters.append([r, 1])
    # refine separation check
    for i, j in itertools.combinations(range(len(clusters)), 2):
        assert abs(clusters[i][0] - clusters[j][0]) > mp.mpf(10) ** -8, "root clusters too close"
    return clusters


def numeric_class(S, F, e):
    """F: three coefficient lists (complex) of degree e.  Returns (m, d, n)."""
    A = S.A
    F = moebius(F, e, (mp.mpc("1.13", "0.21"), mp.mpc("0.37", "-0.55"), mp.mpc("0.29", "0.47"), mp.mpc("1.71", "0.13")))
    pc = {c: padd(padd(F[0], pscale(F[1], c[0])), pscale(F[2], c[1])) for c in A}
    # places
    places = []  # [value, {cell: order}]
    for c in A:
        for r, k in roots_with_mult(pc[c]):
            for pl in places:
                if abs(pl[0] - r) < mp.mpf(10) ** -12:
                    pl[1][c] = k
                    break
            else:
                places.append([r, {c: k}])
    full = mask(A)
    E = [x for x in range(1 << 9) if x & ~full == 0 and bin(x).count("1") % 2 == 0]
    N = set()
    for T in E:
        if all(sum(d.get(c, 0) for c in cells_of(T)) % 2 == 0 for _, d in places):
            N.add(T)
    NW = [T for T in S.W if T in N]
    m = 8 // (len(NW) + 1)
    d = mp.mpf(m * e) / 2
    n = {}
    for T in S.order:
        kind = S.root[T]
        if kind[0] == "E":
            tm, P = S.nodes[kind[1]]
            tri = cells_of(tm)
            mu = sum(min(dd.get(c, 0) for c in tri) for _, dd in places if all(c in dd for c in tri))
            n[T] = mp.mpf(m * mu) / 2
        else:
            n[T] = mp.mpf(0)

    def lead(T):
        v = mp.mpc(1)
        for c in cells_of(T):
            v *= pc[c][0] if abs(pc[c][0]) > TOL else 0
        return v

    def sigma(T):
        lc = mp.mpc(1)
        for c in cells_of(T):
            p = pc[c]
            while abs(p[0]) < TOL:
                p = p[1:]
            lc *= p[0]
        sq = mp.sqrt(lc)
        half = []
        for r, dd in places:
            k = sum(dd.get(c, 0) for c in cells_of(T))
            assert k % 2 == 0
            half.append((r, k // 2))

        def f(x):
            v = sq
            for r, k in half:
                v *= (x - r) ** k
            return v
        return f

    # consistent signs: basis of NW, products for the rest (evaluated at a generic point to fix signs)
    basis = []
    for T in NW:
        sp_ = {0}
        for b in basis:
            sp_ |= {s ^ b for s in sp_}
        if T not in sp_:
            basis.append(T)
    sig = {T: sigma(T) for T in basis}
    x0 = mp.mpc("0.123456789", "0.0987654321")
    for T in NW:
        if T in sig:
            continue
        for rr in range(1, len(basis) + 1):
            for comb in itertools.combinations(basis, rr):
                x = 0
                for b in comb:
                    x ^= b
                if x != T:
                    continue
                ref = mp.mpc(1)
                cnt = {}
                for b in comb:
                    ref *= sig[b](x0)
                    for c in cells_of(b):
                        cnt[c] = cnt.get(c, 0) + 1
                for c, k in cnt.items():
                    o = k - (1 if T >> CELLS.index(c) & 1 else 0)
                    ref /= peval(pc[c], x0) ** (o // 2)
                f = sigma(T)
                sgn = 1 if abs(f(x0) - ref) < abs(f(x0) + ref) else -1
                sig[T] = (lambda f, sgn: (lambda x: sgn * f(x)))(f, sgn)
    for T in NW:
        kind = S.root[T]
        if kind[0] != "r":
            continue
        dg = kind[1]
        M, v1, v2, cT = dg["M"], dg["v1"], dg["v2"], dg["cT"]
        muF = padd(padd(pscale(F[0], M[0]), pscale(F[1], M[1])), pscale(F[2], M[2]))
        if max(abs(x) for x in muF) < TOL:
            # the curve is the diagonal
            x1 = mp.mpc("0.31", "0.17")
            Pt = [peval(f, x1) for f in F]
            Mx = mp.matrix([[v1[0], v2[0]], [v1[1], v2[1]], [v1[2], v2[2]]])
            sol = mp.lu_solve(Mx.T * Mx, Mx.T * mp.matrix(Pt))
            eps = sig[T](x1) / (mp.sqrt(mp.mpc(cT)) * sol[0] * sol[1])
            side = 1 if abs(eps - 1) < TOL else (-1 if abs(eps + 1) < TOL else None)
            assert side is not None
            n[T] = -side * mp.mpf(m) / 2
            continue
        tot = 0
        for r, k in roots_with_mult(muF):
            Pt = [peval(f, r) for f in F]
            Mx = mp.matrix([[v1[0], v2[0]], [v1[1], v2[1]], [v1[2], v2[2]]])
            sol = mp.lu_solve(Mx.T * Mx, Mx.T * mp.matrix(Pt))
            s, w = sol[0], sol[1]
            scale = max(abs(x) for x in Pt)
            if abs(s) < mp.mpf(10) ** -20 * scale or abs(w) < mp.mpf(10) ** -20 * scale:
                assert k == 1, "tangent at a vertex"
                continue
            eps = sig[T](r) / (mp.sqrt(mp.mpc(cT)) * s * w)
            if abs(eps - 1) < TOL:
                tot += k
            elif abs(eps + 1) < TOL:
                tot -= k
            else:
                raise ValueError(f"eps {eps}")
        n[T] = mp.mpf(m) / 2 * tot
    vec = [n[T] for T in S.order]
    return m, d, vec
