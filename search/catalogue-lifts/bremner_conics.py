"""Smooth conics over Q through Bremner's point B, with four further conditions chosen among
  * passing through a crossing point of the cell lines of A_B (triple points of A_B, and double
    points of A_B: at most two of these),
  * tangency to a cell line of A_B,
and their lifts to X_{A_B} (configuration 7b): genus, quotients, rational points.
Rational solutions of the tangency equations are found exactly (Singular through Sage, zero-dimensional
ideals over Q, affine charts).  Run with Sage's Python:
  sage-python -u search/catalogue-lifts/bremner_conics.py
"""
import itertools
import json
import math
import os
import sys

from sage.all import QQ, PolynomialRing, matrix, vector

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ratcurves as rc  # noqa: E402
import sympy as sp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
B = (180625, -41496, 138600)
VALS = {c: B[0] + c[0] * B[1] + c[1] * B[2] for c in rc.CELLS}
A_B = [c for c in rc.CELLS if VALS[c] > 0 and math.isqrt(VALS[c]) ** 2 == VALS[c]]
LINES = {c: (1, c[0], c[1]) for c in A_B}
MONOS = [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(v):
    v = [QQ(x) for x in v]
    den = 1
    for x in v:
        den = den * x.denominator() // math.gcd(den, int(x.denominator()))
    w = [int(x * den) for x in v]
    g = 0
    for x in w:
        g = math.gcd(g, abs(x))
    w = [x // g for x in w]
    for x in w:
        if x:
            return tuple(w) if x > 0 else tuple(-y for y in w)
    return tuple(w)


def crossings():
    pts = {}
    for a, b in itertools.combinations(A_B, 2):
        p = norm(cross(LINES[a], LINES[b]))
        pts.setdefault(p, set()).update({a, b})
    tp = [p for p, cs in pts.items() if len(cs) == 3]
    dp = [p for p, cs in pts.items() if len(cs) == 2]
    return sorted(tp), sorted(dp)


def mono_vals(P):
    return [P[0] ** a * P[1] ** b * P[2] ** c for a, b, c in MONOS]


def tangency_poly(R, lam_conic, line):
    """Discriminant of the conic restricted to the line (quadratic in the conic coefficients)."""
    # two points spanning the line
    ker = matrix(QQ, [list(line)]).right_kernel().basis()
    P0, P1 = [list(v) for v in ker]
    s, w = PolynomialRing(R, 's,w').gens()
    X = [P0[i] * s + P1[i] * w for i in range(3)]
    Qf = sum(cf * X[0] ** a * X[1] ** b * X[2] ** c for cf, (a, b, c) in zip(lam_conic, MONOS))
    A2 = Qf.coefficient({s: 2, w: 0})
    B2 = Qf.coefficient({s: 1, w: 1})
    C2 = Qf.coefficient({s: 0, w: 2})
    return R(B2 ** 2 - 4 * A2 * C2)


def solve_system(points, tangents):
    """Rational conics through B and points, tangent to the given lines."""
    rows = [mono_vals(B)] + [mono_vals(P) for P in points]
    K = matrix(QQ, rows).right_kernel().basis()
    d = len(K)
    if d == 0:
        return []
    if d == 1:
        return [norm(list(K[0]))] if not tangents else []
    R = PolynomialRing(QQ, ['l%d' % i for i in range(d)])
    lam = R.gens()
    conic = [sum(lam[i] * K[i][j] for i in range(d)) for j in range(6)]
    eqs = [tangency_poly(R, conic, LINES[c]) for c in tangents]
    sols = set()
    if d - 1 != len(eqs):
        return []
    det = conic_matrix_sym(conic).det()
    for chart in range(d):
        I = R.ideal(eqs + [lam[chart] - 1] + [lam[j] for j in range(chart)])
        if eqs:
            # remove the families of singular conics that satisfy the tangency equations
            I = I.saturation(R.ideal(det))[0]
        if I.dimension() > 0:
            raise RuntimeError('positive-dimensional after saturation: %s %s' % (points, tangents))
        if I.dimension() < 0:
            continue
        for sol in I.variety():
            coeffs = [QQ(sum(sol[lam[i]] * K[i][j] for i in range(d))) for j in range(6)]
            sols.add(norm(coeffs))
    return sorted(sols)


def conic_matrix_sym(cf):
    a, b, c, d, e, f = cf
    return matrix([[2 * a, d, e], [d, 2 * b, f], [e, f, 2 * c]])


def conic_matrix(cf):
    a, b, c, d, e, f = cf
    return matrix(QQ, [[a, QQ(d) / 2, QQ(e) / 2], [QQ(d) / 2, b, QQ(f) / 2], [QQ(e) / 2, QQ(f) / 2, c]])


def param_through(cf, P):
    """Parametrise the conic through its rational point P by binary quadratic forms in (t, u)."""
    M = conic_matrix(cf)
    P = vector(QQ, P)
    # a line not through P
    for L in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        if vector(QQ, L) * P != 0:
            break
    ker = matrix(QQ, [list(L)]).right_kernel().basis()
    W0, W1 = ker
    tt, uu = rc.t, rc.u
    W = [W0[i] * tt + W1[i] * uu for i in range(3)]
    Pq = [sp.Rational(str(x)) for x in P]
    Ms = [[sp.Rational(str(M[i, j])) for j in range(3)] for i in range(3)]
    QW = sum(W[i] * Ms[i][j] * W[j] for i in range(3) for j in range(3))
    BPW = sum(Pq[i] * Ms[i][j] * W[j] for i in range(3) for j in range(3))
    X = [sp.expand(QW * Pq[i] - 2 * BPW * W[i]) for i in range(3)]
    g = 0
    for x in X:
        g = sp.gcd(g, x)
    X = [sp.expand(sp.cancel(x / g)) for x in X]
    den = sp.ilcm(*[sp.Rational(c).q for x in X for c in sp.Poly(x, tt, uu).coeffs()])
    return tuple(sp.expand(x * den) for x in X)


def main():
    tp, dp = crossings()
    print('A_B', A_B, rc.mask(A_B), 'triple points', tp, 'double points', len(dp), flush=True)
    conds = [('P', p) for p in tp] + [('P', p) for p in dp] + [('T', c) for c in A_B]
    seen, out = set(), []
    nsys = 0
    maxdp = int(os.environ.get('MAXDP', '1'))
    combos = [cb for cb in itertools.combinations(conds, 4)
              if sum(1 for k, v in cb if k == 'P' and v in dp) <= maxdp]
    combos.sort(key=lambda cb: (sum(1 for k, v in cb if k == 'P' and v in dp), sum(1 for k, v in cb if k == 'T')))
    print(len(combos), 'systems', flush=True)
    path = os.path.join(HERE, 'bremner_conics.json')
    start = 0
    if os.environ.get('RESUME') and os.path.exists(path):
        prev = json.load(open(path))
        start = prev.get('systems_done', 0)
        out = prev['conics']
        seen = {tuple(c['conic']) for c in out}
        print('resuming after system', start, flush=True)
    for combo in combos:
        nsys += 1
        if nsys <= start:
            continue
        if nsys % 50 == 0:
            print('... system', nsys, 'conics so far', len(out), flush=True)
            json.dump({'B': B, 'A_B': A_B, 'conics': out, 'systems_done': nsys - 1, 'max_double_points': maxdp},
                      open(path, 'w'), indent=1, default=str)
        points = [v for k, v in combo if k == 'P']
        tangents = [v for k, v in combo if k == 'T']
        for cf in solve_system(points, tangents):
            if cf in seen or conic_matrix(cf).det() == 0:
                continue
            seen.add(cf)
            param = param_through(cf, B)
            info = rc.lift(param, A_B, quotients=False)
            if 'degenerate' not in info and 2 <= info['genus'] <= 10:
                info = rc.lift(param, A_B)
            if 'degenerate' in info:
                continue
            rec = {'conic': cf, 'conditions': [[k, list(v)] for k, v in combo], 'genus': info['genus'],
                   'k': info['k'], 'b': info['b'], 'field_trivial': info['field_trivial'],
                   'param': [str(x) for x in param]}
            if 2 <= info['genus'] <= 10:
                g1 = [rc.genus_one_quotient(q) for q in info['quotients'] if q['genus'] == 1]
                rec['genus_one_quotients'] = g1
                comp = [q for q in g1 if q.get('complete')]
                if comp:
                    rec['proof'] = comp[0]['equation']
                    rec['t_candidates'] = comp[0]['t_values']
                    rec['boards'] = [rc.check_board(param, tu, A_B) for tu in comp[0]['t_values']]
                rec['quotient_genera'] = sorted(q['genus'] for q in info['quotients'])
            out.append(rec)
            if info['genus'] <= 17:
                print(cf, combo, 'genus', info['genus'], 'k', info['k'], 'b', info['b'],
                      'ranks', [q['rank_bounds'] for q in rec.get('genus_one_quotients', [])],
                      rec.get('proof', ''), flush=True)
    print('systems', nsys, 'smooth rational conics', len(out), flush=True)
    json.dump({'B': B, 'A_B': A_B, 'conics': out, 'systems_done': nsys, 'systems_total': len(combos),
               'max_double_points': maxdp}, open(path, 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
