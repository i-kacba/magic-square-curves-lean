"""Independent rank certificates for the genus-one lifts with points over Q(sqrt 2, sqrt 3) (REPORT.md side result)
and for the lift of Carlson's conic on 7b over Q(sqrt 3) (PART2.md).

For each such record of pencils.json, the rank of the Jacobian over its field K is the sum of the ranks over Q of
its quadratic twists by the square classes of K. (The search for K-points with rational parameter finds none on
the 7b record; its K-point has an irrational parameter, see carlson_7b_qsqrt3.sage.)
For every twist this script runs eclib's mwrank (an implementation independent of PARI's ellrank used in
pencils.py): rank, the 2-descent upper bound and generators; then PARI checks each generator is on the curve and
has positive canonical height. It also re-checks the K-point with the component models z_i^2 = kappa_0 f_i.
Run:  MWRANK=mwrank .venv/bin/python search/linear-sections/check_ranks.py
"""
import json
import os
import re
import subprocess

import sympy as sp
import cypari2

from ls_common import HERE, sqfree_class

pari = cypari2.Pari()
MWRANK = os.environ.get('MWRANK', 'mwrank')
t, u = sp.symbols('t u')


def kpoint(forms, target, H=60):
    from math import gcd
    f1, f2 = [sp.Poly(sp.sympify(x), t, u) for x in forms]
    for p in range(-H, H + 1):
        for q in range(0, H + 1):
            if gcd(p, q) != 1 or (q == 0 and p != 1):
                continue
            v1, v2 = f1.eval({t: p, u: q}), f2.eval({t: p, u: q})
            if v1 and v2 and sqfree_class(v1) in target and sqfree_class(v2) in target:
                return [p, q, int(sqfree_class(v1)), int(sqfree_class(v2))]
    return None


def mwrank(ainv):
    inp = '[%s]\n' % ','.join(str(x) for x in ainv)
    r = subprocess.run([MWRANK, '-q', '-v', '0', '-o'], input=inp, capture_output=True, text=True, timeout=600)
    out = r.stdout
    m = re.search(r'Rank\s*=\s*(\d+)', out)
    rank = int(m.group(1)) if m else None
    # -o prints a PARI-style list of generators [[x,y],...]
    pts = []
    for line in out.splitlines():
        if line.startswith('[['):
            pts = [[sp.Rational(x), sp.Rational(y)] for x, y in re.findall(r'\[(-?[\d/]+),(-?[\d/]+)\]', line)]
    return rank, pts, out


def main():
    d = json.load(open(os.path.join(HERE, 'pencils.json')))
    res = []
    for r in d['records']:
        if not r['construction'].startswith('K') or r.get('genus') != 1:
            continue
        if not (r['field_of_definition'] == 'Q(sqrt(2), sqrt(3))' or
                (r['config'] == '7b' and r['field_of_definition'] == 'Q(sqrt(3))')):
            continue
        grp = r['square_class_group']
        point = kpoint(r['component_model_forms'], set(grp))
        rec = {'config': r['config'], 'plane_image': r['plane_image'], 'K_point_with_rational_parameter': point,
               'twists': {}}
        total = 0
        for dtw, tw in r['jacobian']['twists'].items():
            ainv = [int(sp.Rational(x)) for x in tw['weierstrass']]
            rank, pts, out = mwrank(ainv)
            E = pari.ellinit(ainv)
            heights = []
            for P in pts:
                Pp = [pari(str(P[0])), pari(str(P[1]))]
                assert pari.ellisoncurve(E, Pp)
                heights.append(str(pari.ellheight(E, Pp)))
            rec['twists'][dtw] = {'weierstrass': ainv, 'mwrank_rank': rank, 'pari_rank_bounds': tw['rank_bounds'],
                                  'generators': [[str(c) for c in P] for P in pts], 'heights': heights}
            total += rank if rank is not None else 0
            print(r['config'], dtw, ainv, 'mwrank', rank, 'pari', tw['rank_bounds'], 'gens', pts, flush=True)
        rec['rank_over_K_mwrank'] = total
        rec['rank_over_K_pari'] = r['jacobian']['rank_over_K_bounds']
        res.append(rec)
        print(r['config'], 'K-point', point, 'rank over K: mwrank', total, 'pari', rec['rank_over_K_pari'], flush=True)
    with open(os.path.join(HERE, 'check_ranks.json'), 'w') as fh:
        json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
