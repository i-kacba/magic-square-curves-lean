"""Cross-check degrees 1 and 2 with search/low-degree (census_lines.json, census_conics.json).

    python compare_lowdeg.py EXTDIR

Both sides are reduced to orbits of pairs (plane curve over Q, cell set) under the board group,
using plane equations; curves over number fields are compared by their count only (the low-degree
conic census lists them as algebraic solutions of its incidence systems).
"""
import glob
import json
import os
import sys

import sympy as sp

from arrangement import GROUP, CELLS

HERE = os.path.dirname(os.path.abspath(__file__))
LOW = os.path.join(os.path.dirname(HERE), 'low-degree')
m, S, D = sp.symbols('m S D')


def inverse(g):
    for h in GROUP:
        if all(h[1](g[1](P)) == P for P in ((1, 2, 3), (5, -7, 11))):
            return h
    raise ValueError


def normal(F):
    P = sp.Poly(sp.expand(F), m, S, D)
    coeffs = P.coeffs()
    from math import gcd
    from functools import reduce
    den = reduce(lambda a, b: a * b // gcd(a, b), [sp.Rational(c).q for c in coeffs], 1)
    P = P * den
    g = reduce(gcd, [int(c) for c in P.coeffs()])
    P = P * sp.Rational(1, g)
    if P.coeffs()[0] < 0:
        P = -P
    return str(P.as_expr())


def canonical(F, cells):
    best = None
    for g in GROUP:
        gi = inverse(g)
        x = gi[1]((m, S, D))
        F2 = sp.expand(F.subs({m: x[0], S: x[1], D: x[2]}, simultaneous=True))
        key = (normal(F2), tuple(sorted(g[0][tuple(c)] for c in cells)))
        if best is None or key < best:
            best = key
    return best


def squarefree(q):
    q = sp.Rational(q)
    n = q.p * q.q
    sign = -1 if n < 0 else 1
    return sign * sp.Mul(*[p for p, e in sp.factorint(abs(n)).items() if e % 2])


def group_of(gens):
    G = {1}
    for g in gens:
        G |= {int(squarefree(x * g)) for x in G}
    return sorted(G)


def mine(extdir, degree):
    keys = {}
    nonQ = 0
    for path in glob.glob(os.path.join(extdir, '*_d%d.jsonl' % degree)):
        for line in open(path):
            r = json.loads(line)
            for comp in r.get('components', []):
                for cv in comp.get('curves', []):
                    s = cv['sample']
                    if s.get('image_degree') != degree or s.get('base_point_degree'):
                        continue
                    if 'equation_over_Q' not in s:
                        nonQ += 1
                        continue
                    F = sp.sympify(s['equation_over_Q'], locals={'m': m, 'S': S, 'D': D})
                    k = canonical(F, [tuple(c) for c in r['cells']])
                    kap = (cv['lift'].get('kappa') or {}).get('group')
                    keys.setdefault(k, []).append((r['config'], r['pattern'], cv['lift'].get('genus'), kap))
    return keys, nonQ


def theirs_lines():
    d = json.load(open(os.path.join(LOW, 'census_lines.json')))
    keys = {}
    for r in d['records']:
        if r['k'] < 7:
            continue
        a, b, c = r['curve']['equation']
        F = a * m + b * S + c * D
        k = canonical(F, [tuple(x) for x in r['cells']])
        keys[k] = (r['genus'], group_of([squarefree(x['kappa']) for x in r.get('relations', [])]))
    return keys


def theirs_conics():
    d = json.load(open(os.path.join(LOW, 'census_conics.json')))
    keys = {}
    for r in d['records']:
        if r['k'] < 7:
            continue
        F = sp.sympify(r['curve']['equation'].split('=')[0], locals={'m': m, 'S': S, 'D': D})
        k = canonical(F, [tuple(x) for x in r['cells']])
        keys[k] = (r['genus'], group_of([squarefree(x['kappa']) for x in r.get('relations', [])]))
    return keys, d


def main():
    extdir = sys.argv[1]
    for degree, theirs in ((1, theirs_lines), (2, theirs_conics)):
        my, nonQ = mine(extdir, degree)
        th = theirs()
        th_keys = th[0] if isinstance(th, tuple) else th
        my_q = {k for k in my}
        print('degree', degree, 'mine over Q:', len(my_q), 'mine over number fields:', nonQ,
              'theirs over Q (k>=7):', len(th_keys))
        only_mine = sorted(my_q - set(th_keys))
        only_theirs = sorted(set(th_keys) - my_q)
        print('  only in branch-census:', len(only_mine))
        for k in only_mine[:20]:
            print('   ', k, my[k])
        print('  only in low-degree:', len(only_theirs))
        for k in only_theirs[:20]:
            print('   ', k, th_keys[k])
        bad = [k for k in my_q & set(th_keys) if any(g != th_keys[k][0] for _, _, g, _ in my[k])]
        print('  genus disagreements:', len(bad))
        both = [k for k in my_q & set(th_keys) if any(kp is not None for _, _, _, kp in my[k])]
        badk = [k for k in both if any(kp is not None and kp != th_keys[k][1] for _, _, _, kp in my[k])]
        print('  square-class groups compared (parametrisation over Q here):', len(both),
              'disagreements:', len(badk))


if __name__ == '__main__':
    main()
