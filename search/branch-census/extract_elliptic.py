"""Solutions of non-empty elliptic systems (elliptic.py): explicit quartics (Sage's Python).

    sage-python -B extract_elliptic.py RAWDIR/<config>_ell4.jsonl [--out OUT]

For every minimal associated prime of the saturated ideal (variables T, n, p_c, r_c): if its
projective dimension is 0, fix the scale by a non-vanishing p_c or r_c, compute the points over
Qbar, and for each point build the map E -> P^2 in the affine chart x0 = 1 of
E : y^2 = x (x - 1)(x - n), the image quartic by elimination, its degree (birational iff 4) and
whether it is defined over Q.
"""
import json
import sys

from sage.all import (QQ, QQbar, PolynomialRing, ideal, number_field_elements_from_algebraics,
                      gcd, lcm)

from arrangement import INDEX, form, relation_basis
from elliptic import g_h


def sections(types, A, vals, K):
    """Coefficient vectors (1, x, x^2, y) of the kept sections at a point (dict name -> K)."""
    n = vals['n']
    out = {}
    for c in A:
        k = INDEX[c]
        p, r = vals['p%d' % k], vals['r%d' % k]
        tau = types[c]
        if tau == 0:
            out[c] = (p * p, 2 * p * r, r * r, 0)
        else:
            g = {1: (0, 1, 0), 2: (-1, 1, 0), 3: (-n, 1, 0)}[tau]          # in (x0^2, x0x1, x1^2)
            h = {1: (n, -(1 + n), 1), 2: (0, -n, 1), 3: (0, -1, 1)}[tau]
            out[c] = tuple(p * p * g[i] + r * r * h[i] for i in range(3)) + (2 * p * r,)
    return out


def image(K, n, msd):
    """Implicit equation of the image of E by (m, S, D) given as coefficient vectors."""
    # homogeneous elimination with a scale variable w
    Rw = PolynomialRing(K, ['x', 'y', 'w', 'm', 'S', 'D'], order='lex')
    x, y, w, m, S, D = Rw.gens()
    lin = lambda v: v[0] + v[1] * x + v[2] * x * x + v[3] * y
    J = ideal([y * y - x * (x - 1) * (x - n), m - w * lin(msd[0]), S - w * lin(msd[1]),
               D - w * lin(msd[2])])
    E = J.elimination_ideal([x, y, w])
    gens = [g for g in E.gens() if g != 0]
    if not gens:
        return None
    F = min(gens, key=lambda g: g.total_degree())
    return F


def analyse(rec):
    """Records of the plane form (EllipticPlaneSystem): variables T, n, m0..m3, S0..S3, D0..D3,
    the coordinates of m, S, D in the basis (x0^2, x0 x1, x1^2, y)."""
    names = rec['vars']
    R = PolynomialRing(QQ, names, order='degrevlex')
    I = ideal([R(g) for g in rec['gens']])
    out = {'config': rec['config'], 'index': rec['index'], 'types': rec['types'], 'components': []}
    coef = [nm for nm in names if nm[0] in 'mSD']
    for P in I.minimal_associated_primes():
        comp = {'proj_dim': int(P.dimension()) - 1}
        if comp['proj_dim'] != 0:
            comp['gens_sample'] = [str(g) for g in P.gens()[:12]]
            out['components'].append(comp)
            continue
        v = next(R(nm) for nm in coef if P.reduce(R(nm)) != 0)
        J = (P + ideal([v - 1])).elimination_ideal([R('T')])
        keep = [nm for nm in names if nm != 'T']
        R2 = PolynomialRing(QQ, keep, order='degrevlex')
        J = ideal([R2(str(g)) for g in J.gens()])
        pts = J.variety(QQbar)
        comp['points'] = len(pts)
        curves = {}
        for pt in pts:
            vals = {str(k): val for k, val in pt.items()}
            order = sorted(vals)
            K, elts, _ = number_field_elements_from_algebraics([vals[k] for k in order], minimal=True)
            vk = dict(zip(order, elts))
            msd = [[vk['%s%d' % (x, k)] for k in range(4)] for x in 'mSD']
            F = image(K, vk['n'], msd)
            key = str(F)
            try:
                Pq = PolynomialRing(QQ, ['m', 'S', 'D'])
                lc = F.coefficients()[0]
                G = Pq({tuple(e[-3:]): QQ(cf / lc) for e, cf in F.dict().items()})
                key = 'Q:' + str(G)
            except (TypeError, ValueError):
                pass
            e = curves.setdefault(key, {'degree': None if F is None else int(F.total_degree()),
                                        'field_degree': int(K.degree()), 'n': str(vk['n']), 'count': 0,
                                        'map': [[str(c) for c in row] for row in msd]})
            e['count'] += 1
        comp['curves'] = curves
        out['components'].append(comp)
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
