"""Free cells and the reduction to six-square K3 surfaces (PART3.md, section 4), tested on the census.

For a plane curve C and a seven-cell set A, a cell c is free when it lies in no relation T in N(C).
Then the sign change e_c fixes each lifted component Y, so Y is the full preimage of its image Y' on the
six-cell (K3) surface X_{A \\ c}, and Y -> Y' is a double cover. Riemann-Hurwitz:
    2 g(Y) - 2 = 2 (2 g(Y') - 2) + b,
where b is the number of branch points. g(Y') comes from the masks restricted to A \\ c (Theorem C1 of
search/low-degree), and the identity r(A) = r(A \\ c) + 1 is checked on every record.

For every line and smooth conic over Q in search/low-degree/census.json (seven cells), the script
reports: the free cells; for each, (g(Y'), b); and Y^2 from exotic/second/data/negativity.json.
Prediction of the dichotomy (PART3.md, Corollary D): every lift with Y^2 >= 0 has a free cell.

Run from the repository root: .venv/bin/python exotic/second/scripts/free_cells.py
Output: exotic/second/data/free_cells.json
"""
import collections
import json
import os
from itertools import product

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
t, u = sp.symbols('t u')


def f2rank(vecs):
    rows = [int(''.join(map(str, v)), 2) for v in vecs if any(v)]
    rank = 0
    while rows:
        piv = max(rows)
        rows = [min(x, x ^ piv) for x in rows if x != piv]
        rows = [x for x in rows if x]
        rank += 1
    return rank


def lift_data(phi, cells):
    """masks of odd places, r, B, genus, relation group N for the cover defined by `cells`."""
    places = collections.OrderedDict()
    for k, (i, j) in enumerate(cells):
        F = sp.Poly(sp.expand(phi[0] + i * phi[1] + j * phi[2]), t, u)
        _, fac = F.factor_list()
        for g, e in fac:
            if e % 2:
                key = str(sp.Poly(g, t, u).monic().as_expr())
                places.setdefault(key, [0] * len(cells), )[k] = 1
                places[key + '#deg'] = sp.Poly(g, t, u).total_degree()
    masks = [v for kk, v in places.items() if not kk.endswith('#deg')]
    degs = [places[kk + '#deg'] for kk in places if not kk.endswith('#deg')]
    n = len(cells)
    r = f2rank(masks + [[1] * n]) - 1 if masks else 0
    B = sum(degs)
    g = 0 if r == 0 else (B // 2 - 1 if r == 1 else 1 + 2 ** (r - 2) * (B - 4))
    # relations: even subsets orthogonal to... T in N iff sum over T of the per-cell odd vectors = 0,
    # i.e. iff every place has an even number of cells of T in its mask
    N = []
    for bits in product([0, 1], repeat=n):
        if sum(bits) % 2 or sum(bits) == 0:
            continue
        if all(sum(bits[k] * mk[k] for k in range(n)) % 2 == 0 for mk in masks):
            N.append(bits)
    return masks, r, B, g, N


recs = json.load(open(os.path.join(ROOT, 'search', 'low-degree', 'census.json')))['records']
neg = json.load(open(os.path.join(ROOT, 'exotic', 'second', 'data', 'negativity.json')))['records']
Y2 = {(x['curve'], tuple(map(tuple, x['cells']))): x['Y^2'] for x in neg}
rows = []
for rec in recs:
    if rec['k'] != 7 or rec['curve_type'] not in ('line', 'conic') or rec['curve_field'] != 'Q':
        continue
    cells = [tuple(c) for c in rec['cells']]
    phi = [sp.sympify(x, locals={'t': t, 'u': u}) for x in rec['param']]
    masks, r, B, g, N = lift_data(phi, cells)
    assert r == rec['r'] and g == rec['genus'], (rec['equation'], r, rec['r'], g, rec['genus'])
    free = [c for k, c in enumerate(cells) if all(T[k] == 0 for T in N)]
    reductions = []
    for c in free:
        sub = [x for x in cells if x != c]
        _, r2, B2, g2, _ = lift_data(phi, sub)
        assert r2 == r - 1, (rec['equation'], c, r, r2)
        b = 2 * g - 4 * g2 + 2
        reductions.append({'free_cell': c, 'genus_on_K3': g2, 'branch_points_b': b})
    key = (rec['equation'], tuple(cells))
    rows.append({'curve': rec['equation'], 'cells': cells, 'genus': g, 'r': r, 'Y^2': Y2.get(key),
                 'free_cells': free, 'reductions': reductions})
nonneg = [x for x in rows if x['Y^2'] is not None and x['Y^2'] >= 0]
print('records:', len(rows), '| with a free cell:', sum(1 for x in rows if x['free_cells']),
      '| Y^2 >= 0:', len(nonneg), '| Y^2 >= 0 without a free cell:', sum(1 for x in nonneg if not x['free_cells']))
dist = collections.Counter((x['genus'], len(x['free_cells'])) for x in rows)
print('(genus, number of free cells):', dict(sorted(dist.items())))
red = collections.Counter((x['genus'], d['genus_on_K3'], d['branch_points_b']) for x in rows for d in x['reductions'])
print('(g(Y), g(Y\'), b) over all free cells:', dict(sorted(red.items())))
for x in nonneg:
    print('Y^2 >= 0:', x)
json.dump({'records': rows}, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'free_cells.json'), 'w'),
          indent=1, default=str)
