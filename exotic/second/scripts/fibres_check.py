"""Distinct genus <= 1 fibre curves of the quadric fibrations, and a cross-check with the censuses.

Reads exotic/second/data/fibres.json (run fibres.sage first). For each seven-square surface:
 * the distinct plane curves (lines and conics) carrying fibre components of geometric genus <= 1;
 * for conics over Q: comparison with the census of search/low-degree (census.json, records mapped to
   the canonical cell set of the configuration by the board symmetries), restricted to census conics
   tangent to at least four lines of A (exactly the conics lying in some rank-4 pencil);
 * for lines: comparison with surfaces/invariants/lines.json (refereed line census): every genus <= 1
   line here must occur there with the same genus.

Run from the repository root: .venv/bin/python exotic/second/scripts/fibres_check.py
Output: exotic/second/data/fibres_check.json
"""
import json
import os
from fractions import Fraction

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
m, S, D = sp.symbols('m S D')
MATS = [((1, 0), (0, 1)), ((-1, 0), (0, -1)), ((-1, 0), (0, 1)), ((1, 0), (0, -1)),
        ((0, 1), (1, 0)), ((0, -1), (-1, 0)), ((0, -1), (1, 0)), ((0, 1), (-1, 0))]


def act_cell(M, c):
    return (M[0][0] * c[0] + M[0][1] * c[1], M[1][0] * c[0] + M[1][1] * c[1])


def act_form(M, F):
    # cell (i,j) -> M(i,j) means m + i S + j D -> m + (M(i,j)).(S,D); so substitute (S,D) -> M^T (S,D)
    S2 = M[0][0] * S + M[1][0] * D
    D2 = M[0][1] * S + M[1][1] * D
    return sp.expand(F.subs({S: S2, D: D2}, simultaneous=True))


def normal(F):
    P = sp.Poly(sp.expand(F), m, S, D)
    coeffs = P.coeffs()
    g = sp.gcd_list([sp.Integer(c) for c in coeffs]) if all(c.is_integer for c in coeffs) else 1
    F = sp.expand(F / g)
    lead = sp.Poly(F, m, S, D).coeffs()[0]
    if lead < 0:
        F = -F
    return sp.expand(F)


def tangent_cells(F, cells):
    out = []
    for (i, j) in cells:
        # restrict the conic to the line m = -iS - jD and test for a double root
        G = sp.expand(F.subs(m, -i * S - j * D))
        if G == 0:
            continue
        P = sp.Poly(G, S, D)
        if P.total_degree() == 2:
            a = P.coeff_monomial(S ** 2)
            b = P.coeff_monomial(S * D)
            c = P.coeff_monomial(D ** 2)
            if b * b - 4 * a * c == 0:
                out.append((i, j))
    return out


fib = json.load(open(os.path.join(ROOT, 'exotic', 'second', 'data', 'fibres.json')))['records']
cfg = json.load(open(os.path.join(ROOT, 'surfaces', 'invariants', 'configurations.json')))['configurations']
canon = {c['name']: frozenset(map(tuple, c['cells'])) for c in cfg if c['k'] == 7}
census = json.load(open(os.path.join(ROOT, 'search', 'low-degree', 'census.json')))['records']
lines_json = json.load(open(os.path.join(ROOT, 'surfaces', 'invariants', 'lines.json')))['per_configuration']

result = {}
for name, A in sorted(canon.items()):
    recs = fib[name]
    low = [r for r in recs if isinstance(r.get('genus'), int) and r['genus'] <= 1]
    conicsQ, conicsK, lines = {}, {}, {}
    for r in low:
        if r['type'] == 'conic' and r['field'] == 'Q':
            F = normal(sp.sympify(r['curve'], locals={'m': m, 'S': S, 'D': D}))
            conicsQ.setdefault(str(F), r)
        elif r['type'] == 'conic':
            conicsK.setdefault(r['curve'], r)
        else:
            F = normal(sp.sympify(r['curve'], locals={'m': m, 'S': S, 'D': D}))
            lines.setdefault(str(F), r)
    # census conics over Q, mapped to the canonical cell set
    cens = set()
    for rec in census:
        if rec['k'] != 7 or rec['curve_type'] != 'conic' or rec['curve_field'] != 'Q':
            continue
        cells = [tuple(c) for c in rec['cells']]
        F0 = sp.sympify(rec['equation'].split('=')[0], locals={'m': m, 'S': S, 'D': D})
        for M in MATS:
            if frozenset(act_cell(M, c) for c in cells) == A:
                F = normal(act_form(M, F0))
                if len(tangent_cells(F, A)) >= 4:
                    cens.add(str(F))
    mine = set(conicsQ)
    # lines: compare with the refereed line census
    lj = {}
    for r in lines_json[name]:
        Lv = r['line']
        F = normal(Lv[0] * m + Lv[1] * S + Lv[2] * D)
        lj[str(F)] = r['genus']
    line_mismatch = [(F, r['genus'], lj.get(F)) for F, r in lines.items() if lj.get(F) != r['genus']]
    result[name] = {
        'distinct genus<=1 fibre conics over Q': len(conicsQ),
        'distinct genus<=1 fibre conics over quadratic fields': len(conicsK),
        'distinct genus<=1 fibre lines': len(lines),
        'census conics (genus<=1, tangent to >= 4 lines of A), mapped': len(cens),
        'in census but not found here': sorted(cens - mine),
        'found here but not in census': sorted(mine - cens),
        'line genus disagreements with lines.json': line_mismatch,
        'conics': {F: {'genus': r['genus'], 'kappa_classes': sorted({k for _, k in r['kappa']}),
                       'filter_L': r['filter_L'], 'components_over_Q': r['components_over_Q']}
                   for F, r in conicsQ.items()},
        'quadratic conics': {k: {'field': r['field'], 'genus': r['genus'],
                                 'components_over_K_A': r['components_over_K_A']} for k, r in conicsK.items()},
    }
    print(name, {k: (v if not isinstance(v, dict) else len(v)) for k, v in result[name].items()
                 if k not in ('conics', 'quadratic conics')})
json.dump(result, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'fibres_check.json'), 'w'), indent=1,
          default=str)
