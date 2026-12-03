"""Twisted cubics on the seven-cell surfaces X_A (span P^3, net case), by an exact Groebner computation.

Reduction (REPORT.md section 4, Lemmas T1-T3, written proof):
  T1. A twisted cubic C on X_A is the image of P^1 under x_c = q_c(t0, t1), binary cubics without a
      common zero, whose squares satisfy the relations of A.
  T2. For every grid line g = (g1, g2, g3) inside A (g2 the middle cell, l_g1 + l_g3 = 2 l_g2), the
      equation q_g1^2 + q_g3^2 = 2 q_g2^2 in Q-bar[t0, t1] forces
          (q_g1, q_g2, q_g3) = h_g * (p1, p2, p3)(a_g, b_g),
      h_g linear, (a_g, b_g) a basis of linear forms, p1 = a^2 + 2ab - b^2, p2 = a^2 + b^2,
      p3 = -a^2 + 2ab + b^2 (unless the three are proportional: then the plane image is a line, which is
      impossible in odd degree). C passes through a node of X_A over the triple point of g at the root
      t_g of h_g. Two grid lines through one cell have t_g != t_g' (five cell forms cannot vanish together).
  T3. Take two grid lines g, g' in A sharing the cell c0 (every seven-cell configuration has such a pair).
      Reparametrise so that (a_g, b_g) = (t0, t1). Then h_g' divides p_k(t0, t1) (k = position of c0 in
      g), so h_g' is one of the two linear factors of p_k, phi the other, and
          p_k'(a', b') = (c_k / c_k') h_g phi,   k' = position of c0 in g', c_k = p_k(1, 0),
      which gives a' - s1 b' = lam h_g, a' - s2 b' = mu phi, lam mu = c_k / c_k' (s1, s2 the roots of
      p_k'(x, 1), in either order). So the five cells of g u g' are determined by the root of h_g and lam.
      For each of the two remaining cells c', l_c' is a combination of three of these cells and q_c'^2 must
      be the square of a binary cubic w_c'.
Singular decides each system over Q(zeta_8) (sqrt 2 = a - a^3, i = a^2, a^4 + 1 = 0). A solution is a
twisted cubic exactly when the parametrisation has no base point; base points can only sit at the root of
h_g, where the cells of g' other than c0 do not vanish (their p_j have other roots), so every solution is
base-point free, provided h_g differs from h_g' and from phi (imposed by a Rabinowitsch variable z: if
h_g = h_g', all cells vanish at its root and the solution is a conic times a base point; if h_g = phi, a' and b'
are dependent and the cells of g' are proportional).
Run:  .venv/bin/python search/linear-sections/twisted_cubics.py [--galois] [config ...]
(--galois: one system per orbit of Gal(Q(zeta_8)/Q) on the choices of h_g' and of the order of s1, s2; the
configuration data are rational, so conjugate choices give conjugate systems with conjugate solutions.)
"""
import itertools
import json
import os
import subprocess
import sys
import tempfile

import sympy as sp

from ls_common import CELLS, GRID_LINES, form, express, collinear, load_configs, HERE

SINGULAR = os.environ.get('SINGULAR', 'Singular')
CONFIGS = load_configs()
t0, t1 = sp.symbols('t0 t1')
al = sp.Symbol('a')          # zeta_8
SQ2 = al - al**3
II = al**2
P = [lambda x, y: x**2 + 2 * x * y - y**2, lambda x, y: x**2 + y**2, lambda x, y: -x**2 + 2 * x * y + y**2]
ROOTS = [(-1 + SQ2, -1 - SQ2), (II, -II), (1 + SQ2, 1 - SQ2)]   # roots of p_k(x, 1)
LEAD = [1, 1, -1]


def reduce_a(ex):
    return sp.rem(sp.expand(ex), al**4 + 1, al)


def oriented(g):
    for c in g:
        o = [x for x in g if x != c]
        if (o[0][0] + o[1][0], o[0][1] + o[1][1]) == (2 * c[0], 2 * c[1]):
            return (o[0], c, o[1])
    raise ValueError


def systems(A):
    gl = [g for g in GRID_LINES if set(g) <= set(A)]
    g, g2 = next((x, y) for x in gl for y in gl if x < y and set(x) & set(y))
    G, G2 = oriented(g), oriented(g2)
    c0 = (set(g) & set(g2)).pop()
    k, k2 = G.index(c0), G2.index(c0)
    rest = [x for x in A if x not in g and x not in g2]
    e, lam, mu = sp.symbols('e lam mu')
    for chart in ('A', 'B'):
        h = t0 + e * t1 if chart == 'A' else t1
        for hp_root, phi_root in (ROOTS[k], ROOTS[k][::-1]):
            hp = t0 - hp_root * t1
            phi = t0 - phi_root * t1
            for s1, s2 in (ROOTS[k2], ROOTS[k2][::-1]):
                dd = reduce_a((s2 - s1)**2)
                assert dd.is_Rational
                bq = sp.expand((lam * h - mu * phi) * (s2 - s1) / dd)
                aq = sp.expand(s1 * bq + lam * h)
                q = {}
                for j in range(3):
                    q[G[j]] = sp.expand(h * P[j](t0, t1))
                for j in range(3):
                    if G2[j] == c0:
                        continue
                    q[G2[j]] = sp.expand(hp * P[j](aq, bq))
                for x in list(q):
                    q[x] = reduce_a(q[x])
                eqs = [sp.expand(lam * mu - sp.Rational(LEAD[k], LEAD[k2]))]
                # consistency at c0: h' p_k'(a', b') = h p_k(t) modulo lam mu = c_k / c_k'
                chk = reduce_a(sp.expand(hp * P[k2](aq, bq) - q[c0]))
                chk = sp.expand(chk.subs(mu, sp.Rational(LEAD[k], LEAD[k2]) / lam))
                assert sp.simplify(chk) == 0, chk
                basis = [G[0], G[2], next(x for x in G2 if x not in g)]
                assert not collinear(basis)
                ws_all = []
                for ci, cp in enumerate(rest):
                    coeff = express(cp, basis)
                    ws = sp.symbols('w%d_0:4' % ci)
                    ws_all += list(ws)
                    w = sum(ws[j] * t0**(3 - j) * t1**j for j in range(4))
                    q[cp] = w
                    F = sp.expand(sum(coeff[j] * q[basis[j]]**2 for j in range(3)) - w**2)
                    Pp = sp.Poly(F, t0, t1)
                    for j in range(7):
                        eqs.append(reduce_a(Pp.coeff_monomial(t0**(6 - j) * t1**j)))
                zz = sp.Symbol('z')
                if chart == 'A':
                    # h must differ from h' and from phi: otherwise the root of h is a base point
                    # (h = h') or a', b' are dependent (h = phi); both give no twisted cubic.
                    eqs.append(reduce_a(sp.expand(zz * (e + hp_root) * (e + phi_root) - 1)))
                varlist = ([e, zz] if chart == 'A' else []) + [lam, mu] + ws_all
                meta = {'grid_lines': [[list(x) for x in G], [list(x) for x in G2]], 'c0': list(c0),
                        'chart': chart, 'h_prime_root': str(hp_root), 's_order': [str(s1), str(s2)]}
                yield meta, eqs, varlist, q


def run_singular(eqs, varlist):
    def ps(ex):
        ex = sp.expand(ex)
        Pp = sp.Poly(ex, *varlist)
        den = 1
        for cf in Pp.coeffs():
            for term in sp.Add.make_args(sp.expand(cf)):
                den = sp.ilcm(den, sp.fraction(sp.Rational(term.as_coeff_Mul()[0]))[1])
        return str(sp.expand(ex * den)).replace('**', '^')
    script = 'option(redSB);\nring R = (0,a), (%s), dp;\nminpoly = a^4+1;\nideal I = %s;\n' % (
        ','.join(str(v) for v in varlist), ',\n'.join(ps(e) for e in eqs))
    script += 'ideal J = std(I);\nint d = dim(J);\nprint(d);\nif (d >= 0) { print(vdim(J)); print(J); }\nquit;\n'
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as fh:
        fh.write(script)
        fn = fh.name
    try:
        r = subprocess.run([SINGULAR, '-q', fn], capture_output=True, text=True, timeout=1500)
    finally:
        os.unlink(fn)
    return r.stdout


def galois_key(meta):
    """Orbit of (chart, h' root, order of s1, s2) under Gal(Q(zeta_8)/Q): a -> a^k, k = 1, 3, 5, 7."""
    keys = []
    for kk in (1, 3, 5, 7):
        im = [str(reduce_a(sp.sympify(x).subs(al, al**kk))) for x in [meta['h_prime_root']] + meta['s_order']]
        keys.append((meta['chart'],) + tuple(im))
    return min(keys)


def main():
    args = sys.argv[1:]
    galois = '--galois' in args
    names = [x for x in args if not x.startswith('--')] or [n for n in sorted(CONFIGS) if len(CONFIGS[n]) == 7]
    res = []
    for name in names:
        A = CONFIGS[name]
        done = set()
        for meta, eqs, varlist, _q in systems(A):
            if galois:
                gk = galois_key(meta)
                if gk in done:
                    continue
                done.add(gk)
                meta['galois_orbit_key'] = list(gk)
            out = run_singular(eqs, varlist)
            dim = int(out.split()[0]) if out.strip() else None
            meta.update({'config': name, 'dim': dim, 'raw': out[:3000]})
            res.append(meta)
            print(name, meta['chart'], meta['h_prime_root'], meta['s_order'], 'dim', dim, flush=True)
            if dim is not None and dim >= 0:
                print(out[:3000], flush=True)
    tag = ('galois_' if galois else '') + (
        'all' if not [x for x in args if not x.startswith('--')] else '_'.join(names))
    with open(os.path.join(HERE, 'twisted_cubics_%s.json' % tag), 'w') as fh:
        json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
