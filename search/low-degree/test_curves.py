"""Exact analysis of given plane curves against a cell set (PART3.md section 4): geometric genus,
odd places (degree, image, crossing point or not), B, every relation constant kappa (via principal
half-divisors in the function field, so 2-torsion is handled as Theorem C1 requires), and the
Theorem P / Lemma F classification of the pattern.

Run (Sage's Python): sage-python search/low-degree/test_curves.py
"""
import itertools
import json
import os

from sage.all import QQ, PolynomialRing, FunctionField, Curve, squarefree_part

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
R = PolynomialRing(QQ, 'm,S,D')
m, S, D = R.gens()


def configs():
    d = json.load(open(os.path.join(HERE, '..', '..', 'surfaces', 'invariants', 'configurations.json')))
    return {c['name']: [tuple(x) for x in c['cells']] for c in d['configurations']}


CROSS = {}
for c1, c2 in itertools.combinations(CELLS, 2):
    a = (1, c1[0], c1[1])
    b = (1, c2[0], c2[1])
    p = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    g = max(abs(x) for x in p)
    CROSS.setdefault(tuple(QQ(x) / [y for y in p if y][0] for x in p), set()).update((c1, c2))
COINC = {'S=0': (0, 1, 0), 'D=0': (0, 0, 1), 'S=D': (0, 1, -1), 'S=-D': (0, 1, 1)}


def analyse(name, F, A):
    out = {'curve': name, 'equation': str(F), 'cells': [list(c) for c in A]}
    Fb = F.change_ring(QQ)
    out['factorisation_over_Q'] = str(F.factor())
    # function field on the chart m = 1 (the curve is not the line m = 0 here)
    K = FunctionField(QQ, 's')
    s = K.gen()
    Rt = PolynomialRing(K, 'd')
    dd = Rt.gen()
    f1 = F(1, s, dd)
    L = K.extension(f1.monic(), 'y')
    y = L.gen()
    out['geometric_genus'] = int(L.genus())

    def cell(c):
        return 1 + c[0] * s + c[1] * y

    A = list(A)
    c0 = A[0]
    divs = {c: (cell(c) / cell(c0)).divisor() for c in A}
    odd = {}
    for c in A:
        for P, e in divs[c].list():
            if e % 2:
                odd.setdefault(P, set()).add(c)
    places = []
    B = 0
    for P, cs in odd.items():
        deg = P.degree()
        B += deg
        info = {'degree': int(deg), 'odd_cells_vs_c0': sorted(map(list, cs))}
        if deg == 1:
            k, fr, to = P.residue_field()
            pt = None
            for scale in (1, s, y):
                try:
                    vals = [to(1 / scale), to(s / scale), to(y / scale)]
                    if any(v != 0 for v in vals):
                        pt = vals
                        break
                except Exception:
                    continue
            if pt is not None:
                lead = [v for v in pt if v != 0][0]
                pt = tuple(QQ(v / lead) for v in pt)
                info['image'] = [str(v) for v in pt]
                info['crossing_point'] = pt in CROSS
                info['coincidence_lines'] = [nm for nm, Lc in COINC.items()
                                             if sum(a * b for a, b in zip(Lc, pt)) == 0]
        places.append(info)
    out['B'] = int(B)
    out['odd_places'] = places
    # relations and constants: even subsets n with even divisor and principal half-divisor
    rels = []
    for r in range(2, len(A) + 1, 2):
        for n in itertools.combinations(A, r):
            g = 1
            for c in n:
                g *= cell(c)
            g = g / cell(c0) ** r
            dv = g.divisor()
            if any(e % 2 for _, e in dv.list()):
                continue
            half = sum((e // 2) * P for P, e in dv.list())
            V = (-half).basis_function_space()
            if not V:
                rels.append({'cells': [list(c) for c in n], 'kappa': 'not a relation (2-torsion half-divisor)'})
                continue
            h = V[0]
            kap = g / h ** 2
            kq = QQ(kap)
            rels.append({'cells': [list(c) for c in n], 'kappa': int(squarefree_part(kq.numerator() * kq.denominator()))})
    out['relations'] = rels
    classes = sorted({r['kappa'] for r in rels if isinstance(r['kappa'], int)})
    out['kappa_classes'] = classes
    out['trivial'] = classes in ([], [1])
    return out


def main():
    cf = configs()
    curves = [
        ('marks 7d quintic',
         m * (m + S) ** 4 - 2 * D ** 2 * (m ** 3 + 4 * m ** 2 * S + 5 * m * S ** 2 + 2 * S ** 3) + D ** 4 * (5 * m + 4 * S), '7d'),
        ('marks 7g quartic',
         m ** 4 - 2 * m ** 2 * D ** 2 + D ** 4 - 8 * m ** 3 * S + 8 * m * D ** 2 * S + 2 * m ** 2 * S ** 2
         + 14 * D ** 2 * S ** 2 + 8 * m * S ** 3 + S ** 4, '7g'),
        ('Phi (search-lowdeg Theorem Q), S -> -S',
         ((m ** 2 + 4 * m * S - 3 * S ** 2 - D ** 2) ** 2 - 8 * S ** 2 * ((m - S) ** 2 - D ** 2)).subs({S: -S}), '7g'),
    ]
    res = []
    for name, F, cfg in curves:
        r = analyse(name, R(F), cf[cfg])
        r['config'] = cfg
        res.append(r)
        print(name, cfg, 'genus', r['geometric_genus'], 'B', r['B'], 'classes', r['kappa_classes'],
              'odd place degrees', [p['degree'] for p in r['odd_places']], flush=True)
    print('marks 7g quartic == Phi(S -> -S):', R(curves[1][1]) == R(curves[2][1]))
    with open(os.path.join(HERE, 'test_curves.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == '__main__':
    main()
