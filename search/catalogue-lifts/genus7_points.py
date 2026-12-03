"""Rational points on the genus-7 lifts (genus7.json): local solubility of the genus-one
quotient, rational points of small height on the base, and the rational singular points of the
relation curves.  Exact integer arithmetic.  Run after genus7.py:
  .venv/bin/python -B search/catalogue-lifts/genus7_points.py [H]
"""
import json
import math
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from localsol import locally_soluble  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
x, u = sp.symbols('x u')


def coeffs_of(form):
    P = sp.Poly(sp.expand(form), x, u)
    d = P.total_degree()
    return [int(P.coeff_monomial(x ** (d - k) * u ** k)) for k in range(d + 1)]


def real_soluble(form):
    f = sp.Poly(sp.expand(form).subs(u, 1), x)
    if f.degree() < sp.Poly(sp.expand(form), x, u).total_degree():
        return True  # root at u = 0 (x : u) = (1 : 0) is a real point with y = 0... checked below
    if sp.real_roots(f):
        return True
    return f.LC() > 0


def bad_primes(form):
    f = sp.Poly(sp.expand(form).subs(u, 1), x)
    disc = int(sp.discriminant(f.as_expr(), x)) if f.degree() > 0 else 1
    ps = set(sp.factorint(2 * abs(disc) * abs(int(f.LC())) * 3).keys())
    for c in f.all_coeffs():
        if c:
            ps |= set(sp.factorint(abs(int(c))).keys())
    return sorted(p for p in ps if p > 1)


def is_square(n):
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def search(eqs, H):
    """Primitive (a, b), |a|, b <= H (b >= 0), with all eqs[i](a, b) squares (eqs: coefficient lists)."""
    found = []
    filt = [(p, {(r * r) % p for r in range(p)}) for p in (64, 63, 65, 11, 17, 19, 23, 29, 31, 37)]
    for b in range(0, H + 1):
        for a in range(-H, H + 1):
            if b == 0 and a != 1:
                continue
            if math.gcd(a, b) != 1:
                continue
            ok = True
            vals = []
            for cf in eqs:
                d = len(cf) - 1
                val = 0
                for k, c in enumerate(cf):
                    val += c * a ** (d - k) * b ** k
                for p, qr in filt:
                    if val % p not in qr:
                        ok = False
                        break
                if not ok or not is_square(val):
                    ok = False
                    break
                vals.append(val)
            if ok:
                found.append((a, b))
    return found


def main():
    H = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    data = json.load(open(os.path.join(HERE, 'genus7.json')))
    cd = {c['id']: c for c in json.load(open(os.path.join(HERE, 'curves_data.json')))['curves']}
    out = []
    for r in data:
        rec = {'curve': r['curve'], 'mask': r['mask'], 'config': r['config']}
        g1 = [q for q in r['quotients'] if q['genus'] == 1][0]
        form = sp.sympify(g1['odd'], locals={'x': x, 'u': u}) * g1['kappa']
        cf = coeffs_of(form)
        ps = bad_primes(form)
        loc = {p: locally_soluble(cf, p) for p in ps}
        rec['genus_one_quotient'] = {'equation': 'y^2 = %s' % sp.expand(form), 'real': real_soluble(form),
                                     'local': loc, 'rank_bounds': g1.get('rank_bounds'),
                                     'torsion': g1.get('torsion'), 'conductor': g1.get('conductor')}
        # point search on Y: the three basis equations z_i^2 = l_ci l_c0, as forms in (x, u)
        eqs = []
        for e in r['equations']:
            rhs = e.split('=', 1)[1]
            eqs.append(coeffs_of(sp.sympify(rhs, locals={'x': x, 'u': u})))
        pts = search(eqs, H)
        rec['points_on_Y_height_le_%d' % H] = pts
        print('%s %s %s: genus-one quotient %s  real %s  local %s  rank %s  | Y(Q) points with height <= %d: %s' % (
            r['curve'], r['config'], r['mask'], rec['genus_one_quotient']['equation'], rec['genus_one_quotient']['real'],
            loc, g1.get('rank_bounds'), H, pts), flush=True)
        out.append(rec)
    # rational singular points of the relation curves (images of conjugate parameter pairs)
    sing = {}
    for name in ('012', '021', '102'):
        c = cd['profile-' + name]
        sing[name] = [{'point': o['point'], 'n_points': o['n_points'], 'branches': o['branches_per_point'],
                       'place_degrees': o['place_degrees']} for o in c['singular_orbits']]
        print('profile', name, 'singular points:', sing[name])
    json.dump({'lifts': out, 'singular_points': sing}, open(os.path.join(HERE, 'genus7_points.json'), 'w'),
              indent=1, default=str)


if __name__ == '__main__':
    main()
