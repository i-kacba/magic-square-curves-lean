"""Seven- and eight-square families over the fields of definition of the lifts (PART2.md, section 5).

For every non-degenerate line or rational conic with a lift of genus <= 1 (census.json, k = 7, 8)
and for the genus-one quartic Phi, let G = <kappa> in Q^*/Q^*2 be the group of relation constants
and K = Q(sqrt G) the field of definition of the lifted components (Proposition C2).

Genus 1 (B = 4): the components are unramified covers of the genus-one quotient
Y': z^2 = prod_{c in n} l_c for a relation-free set n whose odd support is all four branch
places; so Jac(component) is isogenous over K to E = Jac(Y'), which is defined over Q, and
rank E(K) = sum over delta in G of rank E^(delta)(Q).
Rational points: a rational parameter t with all A-cells in one coset of G gives a K-point of
the lift (a rational board whose seven entries are squares in K); it lies on the twist of Y' by
delta = class of prod_{c in n} l_c(t), whose Jacobian is E^(delta).  If such a t is non-degenerate
and rank E^(delta)(Q) >= 1, there are infinitely many rational boards with seven entries squares
in K (each such entry is a square or a G-multiple of a square in Q).

Genus 0: the same search; a non-degenerate rational t gives a rational curve of such boards.

Run: .venv/bin/python -I search/low-degree/quadratic_families.py   (minutes; ellrank)
Writes search/low-degree/quadratic_families.json and prints a table.
"""
import itertools
import json
import os
import sys
from fractions import Fraction

import sympy as sp
import cypari2

pari = cypari2.Pari()
pari.allocatemem(400 * 10**6, silent=True)
HERE = os.path.dirname(os.path.abspath(__file__))
t, u = sp.symbols('t u')
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def sqfree(n):
    return int(pari.core(n))


def qclass(q):
    q = Fraction(q)
    return sqfree(q.numerator * q.denominator)


def span(gens):
    s = {1}
    for g in gens:
        s |= {sqfree(x * g) for x in s}
    return sorted(s)


def config_names():
    d = json.load(open(os.path.join(HERE, '..', '..', 'surfaces', 'invariants', 'configurations.json')))
    names = {}
    for c in d['configurations']:
        for orb in c['orbit']:
            names[tuple(sorted(tuple(x) for x in orb))] = c['name']
    return names


def odd_part(F):
    const, facs = sp.factor_list(sp.expand(F), t, u)
    w = sp.Integer(1)
    for f, e in facs:
        if e % 2:
            w *= f
    return sp.Rational(const), sp.expand(w)


def jacobian_of_quartic(const, w):
    """Weierstrass model (PARI ell) of the Jacobian of z^2 = const * w(t, 1)."""
    q = sp.expand(const * w.subs(u, 1))
    den = sp.ilcm(*[sp.Rational(c).q for c in sp.Poly(q, t).all_coeffs()])
    q = sp.expand(q * den * den)
    pq = pari(str(q).replace('**', '^').replace('t', 'x'))
    E = pari.ellinit(pari.ellfromeqn(pari('y^2') - pq))
    return pari.ellminimalmodel(E)


def rank_bounds(E):
    try:
        r = pari.ellrank(E)
        return [int(r[0]), int(r[1])]
    except Exception as exc:  # pragma: no cover
        return None


def search_points(L, A, G, height):
    """Rational t = a/b (|a|, b <= height) with all A-cells non-zero and in one coset of G."""
    Gs = set(G)
    found = []
    seen = set()
    for a in range(-height, height + 1):
        for b in range(1, height + 1):
            if sp.gcd(a, b) != 1:
                continue
            vals = {c: sp.Rational(L[c].subs({t: a, u: b})) for c in CELLS}
            Av = [vals[c] for c in A]
            if any(v == 0 for v in Av):
                continue
            c0 = qclass(Av[0])
            if all(sqfree(qclass(v) * c0) in Gs for v in Av):
                distinct = len(set(vals.values())) == 9 and all(v != 0 for v in vals.values())
                key = (a, b)
                if key in seen:
                    continue
                seen.add(key)
                found.append({'t': '%d/%d' % (a, b), 'mSD': None, 'distinct_nonzero': distinct,
                              'values': [str(vals[c]) for c in CELLS]})
    return found


def main():
    names = config_names()
    d = json.load(open(os.path.join(HERE, 'census.json')))
    out = []
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else None
    for rec in d['records']:
        if limit is not None and len(out) >= limit:
            break
        if rec['k'] not in (7, 8) or rec['genus'] > 1 or rec.get('degenerate'):
            continue
        if rec['curve_type'] not in ('line', 'conic') or not rec.get('param'):
            continue
        A = [tuple(c) for c in rec['cells']]
        G = span(rec['field_generators'])
        m, S, D = [sp.sympify(x) for x in rec['param']]
        L = {c: sp.expand(m + c[0] * S + c[1] * D) for c in CELLS}
        row = {'config': names[tuple(sorted(A))], 'curve': rec['curve_type'], 'equation': rec['equation'],
               'cells': rec['cells'], 'genus': rec['genus'], 'B': rec['B'], 'G': G}
        if rec['genus'] == 1:
            best = None
            for r in range(2, len(A) + 1, 2):
                for n in itertools.combinations(A, r):
                    const, w = odd_part(sp.Mul(*[L[c] for c in n]))
                    if w != 1 and sp.Poly(w, t, u).total_degree() == 4:
                        best = (n, const, w)
                        break
                if best:
                    break
            n, const, w = best
            E = jacobian_of_quartic(const, w)
            row['quotient_cells'] = [list(c) for c in n]
            row['E'] = [str(x) for x in E[:5]]
            row['conductor'] = str(pari.ellglobalred(E)[0])
            row['twist_ranks'] = {}
            for delta in G:
                disc = delta if delta % 4 == 1 else 4 * delta
                Ed = pari.ellminimalmodel(pari.ellinit(pari.elltwist(E, disc))) if delta != 1 else E
                row['twist_ranks'][str(delta)] = rank_bounds(Ed)
            lo = sum(v[0] for v in row['twist_ranks'].values() if v)
            hi = sum(v[1] for v in row['twist_ranks'].values() if v)
            row['rank_over_K'] = [lo, hi]
        pts = search_points(L, A, G, 12)
        row['rational_points'] = len(pts)
        row['nondegenerate_points'] = [p for p in pts if p['distinct_nonzero']][:3]
        if rec['genus'] == 1 and pts:
            # twist class of each found point and the Q-rank of that twist
            tw = {}
            for p in pts:
                a, b = [int(x) for x in p['t'].split('/')]
                v = sp.Rational(sp.Mul(*[L[c] for c in n]).subs({t: a, u: b}))
                delta = qclass(v)
                tw.setdefault(str(delta), 0)
                tw[str(delta)] += 1
            row['points_by_twist'] = tw
        out.append(row)
        print(row['config'], row['curve'], row['equation'], 'g', row['genus'], 'G', G,
              'rankK', row.get('rank_over_K'), 'pts', row['rational_points'],
              'nondeg', len(row['nondegenerate_points']), row.get('points_by_twist', ''), flush=True)
    with open(os.path.join(HERE, 'quadratic_families.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
