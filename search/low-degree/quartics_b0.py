"""Plane quartics of geometric genus one with B = 0 for a seven-cell set (REPORT.md, Theorem Q).

By Lemma Q1 of the report, if a plane quartic C of geometric genus one has even contact
divisors with seven cell lines, these split 2+2+2+1 into the four classes D with 2D = H on the
normalisation, the two lines of a class meet at the image p of the vertex of the corresponding
cone, and over Q-bar
    F = (c P - Q - mu^2)^2 - 4 mu^2 Q,   Q = l_a l_a',  P = l_b l_b'
for two of the pairs, with c != 0 a constant and mu a linear form.  The third pair (e, e')
and the single line f are components of the contour pairs
    G(lam) = lam mu^2 + (1 - lam) Q - lam (1 - lam) c P.
For every seven-cell orbit representative A and every split of A into three pairs and a single
we solve: G(lam) = sig l_e l_e' (6 equations), G(lam2) vanishes on l_f (3 equations), with
c sig lam (1 - lam) != 0.

Run (Sage's Python): sage-python search/low-degree/quartics_b0.py
Writes search/low-degree/quartics_b0.json.
"""
import itertools
import json
import os
import sys

from sage.all import QQ, QQbar, PolynomialRing, matrix, vector, Curve

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
SYMS = [((p0, p1), (s0, s1)) for (p0, p1) in ((0, 1), (1, 0)) for s0 in (1, -1) for s1 in (1, -1)]


def act_set(g, A):
    perm, sg = g
    return tuple(sorted((sg[0] * c[perm[0]], sg[1] * c[perm[1]]) for c in A))


def orbit_reps(k):
    return sorted({min(act_set(g, A) for g in SYMS) for A in itertools.combinations(CELLS, k)})


R = PolynomialRing(QQ, 'c,m0,m1,m2,lam,sig,lam2,w,x,y,z,s,t')
c_, m0, m1, m2, lam, sig, lam2, w_, x, y, z, s, t = R.gens()
UNK = [c_, m0, m1, m2, lam, sig, lam2, w_]
RU = PolynomialRing(QQ, 'c,m0,m1,m2,lam,sig,lam2,w')


def lform(cell):
    return x + cell[0] * y + cell[1] * z


def coeffs_xyz(G):
    """Coefficients of G (polynomial in x,y,z with coefficients in the unknowns)."""
    out = {}
    for mon, coef in G.dict().items():
        key = mon[8:11]
        out[key] = out.get(key, 0) + coef * R.monomial(*(list(mon[:8]) + [0] * 5))
    return [RU(str(v)) for v in out.values() if v != 0]


def restrict_to_line(G, cell):
    l = vector(QQ, [1, cell[0], cell[1]])
    p, q = matrix(QQ, [list(l)]).right_kernel().basis()
    H = G.subs({x: s * p[0] + t * q[0], y: s * p[1] + t * q[1], z: s * p[2] + t * q[2]})
    out = {}
    for mon, coef in H.dict().items():
        key = mon[11:13]
        out[key] = out.get(key, 0) + coef * R.monomial(*(list(mon[:8]) + [0] * 5))
    return [RU(str(v)) for v in out.values() if v != 0]


def splits(A):
    for f in A:
        rest = [c for c in A if c != f]
        # perfect matchings of 6 elements
        def matchings(items):
            if not items:
                yield []
                return
            a = items[0]
            for k in range(1, len(items)):
                b = items[k]
                for mm in matchings(items[1:k] + items[k + 1:]):
                    yield [(a, b)] + mm
        for mm in matchings(rest):
            yield f, mm


ROTATE = '--rotate' in sys.argv


def main():
    mu = m0 * x + m1 * y + m2 * z
    results = []
    nsys = 0
    for A in orbit_reps(7):
        for f, pairs in splits(A):
            nsys += 1
            if ROTATE:  # cross-check: the third pair plays the role of Q, the first that of P
                pairs = [pairs[2], pairs[0], pairs[1]]
            (a, a2), (b, b2), (e, e2) = pairs
            Q = lform(a) * lform(a2)
            P = lform(b) * lform(b2)
            G = lam * mu ** 2 + (1 - lam) * Q - lam * (1 - lam) * c_ * P - sig * lform(e) * lform(e2)
            G2 = lam2 * mu ** 2 + (1 - lam2) * Q - lam2 * (1 - lam2) * c_ * P
            eqs = coeffs_xyz(G) + restrict_to_line(G2, f)
            cc, lm, sg = RU('c'), RU('lam'), RU('sig')
            eqs.append(RU('w') * cc * sg * lm * (1 - lm) - 1)
            I = RU.ideal(eqs)
            dim = I.dimension()
            if dim < 0:
                continue
            rec = {'A': [list(cl) for cl in A], 'single': list(f), 'pairs': [[list(p[0]), list(p[1])] for p in pairs],
                   'dimension': int(dim)}
            if dim == 0:
                sols = []
                for so in I.variety(QQbar):
                    sols.append({str(k): str(v) for k, v in so.items()})
                rec['solutions'] = sols
            results.append(rec)
            print('nonempty', rec['A'], rec['single'], rec['pairs'], 'dim', dim, flush=True)
    out = {'n_systems': nsys, 'nonempty': results}
    with open(os.path.join(HERE, 'quartics_b0%s.json' % ('_rotated' if ROTATE else '')), 'w') as fh:
        json.dump(out, fh, indent=1)
    print('systems', nsys, 'nonempty', len(results))


if __name__ == '__main__':
    main()
