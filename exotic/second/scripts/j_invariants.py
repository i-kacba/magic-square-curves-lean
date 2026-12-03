"""j-invariants of the INTERMEDIATE double covers of the genus-one lifts in search/low-degree/census.json
(kills the CM idea, IDEAS.md #5).

For a rational plane curve with B = 4 branch places, every lifted component is an unramified cover of the
double cover of P^1 branched at the four places (the all-ones character is in the mask space when B = 4),
hence isogenous to it. The script computes the j-invariant of that intermediate double cover from the
binary quartic prod(branch places) via the classical invariants I, J: j = 6912 I^3 / (4 I^3 - J^2).
It is NOT in general the j-invariant of the lift (for r = 2 the lift is a degree-two etale cover; e.g. on
the 7d conic 3m^2 = 4(D^2 + DS + S^2) the intermediate cover has j = 4000/9 and the lift 16000/3, see
reviews/ns-field/). CM is an isogeny invariant, so a non-integral j still shows that the lift is not CM.

Run from the repository root: .venv/bin/python exotic/second/scripts/j_invariants.py
Output: exotic/second/data/j_invariants.json
"""
import collections
import json
import os

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
t, u = sp.symbols('t u')


def j_of_quartic(q):
    P = sp.Poly(sp.expand(q), t, u)
    a, b, c, d, e = [P.coeff_monomial(t ** (4 - i) * u ** i) for i in range(5)]
    I = 12 * a * e - 3 * b * d + c ** 2
    J = 72 * a * c * e + 9 * b * c * d - 27 * a * d ** 2 - 27 * e * b ** 2 - 2 * c ** 3
    return sp.Rational(6912) * I ** 3 / (4 * I ** 3 - J ** 2)


recs = json.load(open(os.path.join(ROOT, 'search', 'low-degree', 'census.json')))['records']
count = collections.Counter()
for r in recs:
    if r['k'] < 7 or r['genus'] != 1 or r['B'] != 4 or r['curve_field'] != 'Q':
        continue
    q = sp.prod([sp.sympify(x, locals={'t': t, 'u': u}) for x in r['branch_places']])
    j = j_of_quartic(q)
    count[(r['k'], r['curve_type'], str(j), j.q == 1)] += 1
rows = [{'k': k, 'curve_type': ct, 'j_intermediate_double_cover': j, 'integral': integ, 'count': n}
        for (k, ct, j, integ), n in sorted(count.items(), key=str)]
for x in rows:
    print(x)
print('non-integral j (no CM) occur:', any(not x['integral'] for x in rows))
json.dump(rows, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'j_invariants.json'), 'w'), indent=1)
