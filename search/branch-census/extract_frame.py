"""Solutions of the non-empty conic-frame systems (frame.py), with Sage's Python.

    sage-python -B extract_frame.py FRAME_RECORDS.jsonl [--out OUT.jsonl]

For each minimal prime of the saturated ideal: fix the scale by a non-vanishing entry of C', compute
the points over Qbar; for each point, the plane curve B is the image of the conic C' under
y -> (y1^2 : y2^2 : y3^2) = (l_c1 : l_c2 : l_c3).  Its equation is the norm
prod_{signs} C'(+-sqrt z1, +-sqrt z2, +-sqrt z3) (four sign classes) with z_i = l_ci(m, S, D).
A rational parametrisation of B comes from one of C' (a point of C' on y3 = 0, over a quadratic
extension if needed); lift.py then gives b, r and the genus of the lift.
"""
import json
import sys

from sage.all import (QQ, QQbar, PolynomialRing, ideal, matrix, number_field_elements_from_algebraics,
                      gcd)

from arrangement import form
import lift
from extract import equation_field, theorem_f_flag, implicit, rational_form


def conic_norm(Cm, z):
    """prod over (1,1,1),(1,1,-1),(1,-1,1),(-1,1,1) of C'(s * sqrt z), as a polynomial in z."""
    R = z[0].parent()
    c11, c12, c13 = Cm[0]
    c22, c23 = Cm[1][1], Cm[1][2]
    c33 = Cm[2][2]
    # C'(y) = A + 2 B with A = sum c_ii z_i, B = c12 y1 y2 + c13 y1 y3 + c23 y2 y3
    # prod over the 4 sign classes of (A + 2B_s) expands to a polynomial in z (exact formula below)
    P = PolynomialRing(R, ['w1', 'w2', 'w3'])
    w1, w2, w3 = P.gens()
    A = c11 * w1 ** 2 + c22 * w2 ** 2 + c33 * w3 ** 2
    prod = 1
    for s in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)):
        prod *= A + 2 * (c12 * s[0] * s[1] * w1 * w2 + c13 * s[0] * s[2] * w1 * w3
                         + c23 * s[1] * s[2] * w2 * w3)
    out = 0
    for (e1, e2, e3), c in prod.dict().items():
        assert e1 % 2 == 0 and e2 % 2 == 0 and e3 % 2 == 0
        out += c * z[0] ** (e1 // 2) * z[1] ** (e2 // 2) * z[2] ** (e3 // 2)
    return out


def analyse(rec):
    names = rec['vars']
    R = PolynomialRing(QQ, names, order='degrevlex')
    I = ideal([R(g) for g in rec['gens']])
    A = [tuple(c) for c in rec['cells']]
    frame = [tuple(c) for c in rec['frame']]
    M = matrix(QQ, [form(c) for c in frame])
    Minv = M.inverse()
    out = {'config': rec['config'], 'b': 0, 'degree': 4, 'components': []}
    centries = ['c11', 'c12', 'c13', 'c22', 'c23', 'c33']
    for P in I.minimal_associated_primes():
        comp = {'proj_dim': int(P.dimension()) - 1}
        if comp['proj_dim'] != 0:
            comp['gens_sample'] = [str(g) for g in P.gens()[:12]]
            out['components'].append(comp)
            continue
        v = next(R(n) for n in centries if P.reduce(R(n)) != 0)
        J = (P + ideal([v - 1])).elimination_ideal([R(n) for n in names if n not in centries])
        R2 = PolynomialRing(QQ, centries, order='degrevlex')
        J = ideal([R2(str(g)) for g in J.gens()])
        pts = J.variety(QQbar)
        comp['points'] = len(pts)
        curves = {}
        for pt in pts:
            vals = [pt[R2(n)] for n in centries]
            K, el, _ = number_field_elements_from_algebraics(vals, minimal=True)
            c11, c12, c13, c22, c23, c33 = el
            Cm = [[c11, c12, c13], [c12, c22, c23], [c13, c23, c33]]
            P3 = PolynomialRing(K, ['m', 'S', 'D'])
            m, S, D = P3.gens()
            z = [sum(QQ(form(c)[k]) * g for k, g in enumerate((m, S, D))) for c in frame]
            F = conic_norm(Cm, z)
            Fq = rational_form(F)
            key = ('Q:' + str(Fq)) if Fq is not None else ('K:' + str(F))
            e = curves.setdefault(key, {'count': 0, 'conic': [str(x) for x in el], 'field': str(K.defining_polynomial()),
                                        'equation': str(Fq if Fq is not None else F),
                                        'equation_over_Q': Fq is not None,
                                        'degree': int(F.total_degree())})
            e['count'] += 1
            if e['count'] == 1:
                e['equation_field'] = equation_field(F)
                flag = theorem_f_flag(rec['config'], e['equation_field'])
                if flag:
                    e['theorem_F_flag'] = flag
                e.update(parametrise_and_lift(Cm, K, Minv, A, F))
        comp['curves'] = curves
        out['components'].append(comp)
    out['complete'] = all('curves' in c for c in out['components'])
    return out


def parametrise_and_lift(Cm, K, Minv, A, F):
    """Parametrise C' through a point on y3 = 0 (or y2 = 0), map to the plane, lift data."""
    from sage.all import PolynomialRing as PR
    Kx = PR(K, 'x')
    x = Kx.gen()
    c11, c12, c13 = Cm[0]
    c22, c23, c33 = Cm[1][1], Cm[1][2], Cm[2][2]
    # point (p1 : p2 : 0) with c11 p1^2 + 2 c12 p1 p2 + c22 p2^2 = 0
    q = c11 * x ** 2 + 2 * c12 * x + c22
    fac = [f for f, _ in q.factor()] if q.degree() > 0 else []
    if q.degree() == 2 and all(f.degree() == 2 for f in fac):
        L = K.extension(fac[0], 'b')
        L = L.absolute_field('c')
        emb = L.structure()[1]
        Cm = [[emb(e) for e in row] for row in Cm]
        root = (fac[0].change_ring(emb)).roots()[0][0]
        K2 = L
    else:
        K2 = K
        root = q.roots()[0][0] if q.degree() > 0 else None
    pt = [root, 1, 0] if root is not None else [1, 0, 0]
    Kt = PR(K2, 't')
    t = Kt.gen()
    Cmat = matrix(K2, Cm)
    p = matrix(K2, [pt]).transpose()
    # lines through p: points p + t w for a direction w; second intersection
    w1 = matrix(K2, [[0], [0], [1]]) if pt[2] == 0 else matrix(K2, [[0], [1], [0]])
    w2 = matrix(K2, [[1], [0], [0]]) if pt[0] == 0 else matrix(K2, [[0], [1], [0]]) if pt[2] == 0 else matrix(K2, [[1], [0], [0]])
    # direction d(t) = w1 + t w2; point y = Q(d) p - 2 B(p, d) d  (second intersection, homogeneous)
    dvec = [w1[i, 0] + t * w2[i, 0] for i in range(3)]
    Q = lambda a, b: sum(a[i] * Cmat[i, j] * b[j] for i in range(3) for j in range(3))
    pv = [p[i, 0] for i in range(3)]
    yv = [Q(dvec, dvec) * pv[i] - 2 * Q(pv, dvec) * dvec[i] for i in range(3)]
    zz = [yy ** 2 for yy in yv]
    msd = [sum(Minv[i, j] * zz[j] for j in range(3)) for i in range(3)]
    g = gcd(msd)
    msd = [Kt(x_ // g) for x_ in msd]
    out = {'param_field_degree': int(K2.degree()), 'param_degree': int(max(f.degree() for f in msd))}
    try:
        ld = lift.lift_data(msd[0], msd[1], msd[2], 4, A)
        out['lift'] = {k: v for k, v in ld.items()}
    except Exception as exc:
        out['lift'] = {'error': repr(exc)}
    forms = lift.cell_forms(*msd)
    from itertools import combinations
    from arrangement import CELLS
    out['zero_cells'] = [list(c) for c in CELLS if forms[c] == 0]
    out['equal_cells'] = [[list(a), list(b)] for a, b in combinations(CELLS, 2) if forms[a] == forms[b]]
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('records')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    fh = open(args.out, 'a') if args.out else sys.stdout
    for line in open(args.records):
        rec = json.loads(line)
        if rec.get('result') != 'nonempty':
            continue
        fh.write(json.dumps(analyse(rec)) + '\n')
        fh.flush()


if __name__ == '__main__':
    main()
