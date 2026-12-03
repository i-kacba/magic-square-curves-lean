"""Two exact checks for PART2.md (items 7 and 8).

1. For all 78 four-sets T of cells with no collinear triple: the del Pezzo character c_T of
   data/ns_field.json equals the square class of prod(lambda_c), where sum lambda_c l_c = 0 is the
   linear relation of the four cell forms (the discriminant of the rank-4 quadric
   sum lambda_c x_c^2 = 0, i.e. the field of its two rulings).
2. For every line lift of genus <= 1 on the seven-square surfaces in surfaces/invariants/lines.json
   (cell lines included): every relation constant kappa lies in Gamma_A (the square classes generated
   by the characters of NS(X~_A)), i.e. the components are defined over K_A.

Run from the repository root: .venv/bin/python exotic/second/scripts/quadric_disc.py
Output: exotic/second/data/quadric_disc.json
"""
import json
import os

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def sqf(x):
    x = sp.Rational(x)
    n = x.p * x.q
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


ns = json.load(open(os.path.join(ROOT, 'exotic', 'second', 'data', 'ns_field.json')))
agree = []
for key, c in ns['dP_characters'].items():
    T = [CELLS[int(k)] for k in key.split(',')]
    lam = sp.Matrix([(1, i, j) for i, j in T]).T.nullspace()[0]
    lam = lam * sp.lcm([x.q for x in lam])
    agree.append(sqf(sp.prod(lam)) == c)
print('c_T = square class of prod(lambda):', sum(agree), 'of', len(agree))

lines = json.load(open(os.path.join(ROOT, 'surfaces', 'invariants', 'lines.json')))['per_configuration']
viol, count = [], 0
for name, lst in lines.items():
    if not name.startswith('7'):
        continue
    gamma = set(ns['configurations'][name]['square_class_group'])
    for r in lst:
        if r['genus'] > 1:
            continue
        count += 1
        for k in r.get('kappa', []):
            if sqf(k['kappa']) not in gamma:
                viol.append((name, r['equation'], k))
print('line lifts of genus <= 1 checked:', count, '| kappa outside Gamma_A:', viol)
json.dump({'c_T_equals_discriminant': f'{sum(agree)}/{len(agree)}', 'line_lifts_checked': count,
           'violations': viol},
          open(os.path.join(ROOT, 'exotic', 'second', 'data', 'quadric_disc.json'), 'w'), indent=1)
