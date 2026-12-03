"""Rational quartics on the seven-cell surfaces (root degree 4), by the grid-line normal form.

Lemma Q1 (PART2.md section 2, written proof): if x_c = q_c(t0, t1) (binary quartics, no common zero) maps P^1 onto
a curve whose plane image is not a line, then for every grid line g = (g1, g2, g3) in A (middle cell g2)
    (A)  (q_g1, q_g2, q_g3) = h_g * p(a_g, b_g),  h_g quadratic, (a_g, b_g) a basis of linear forms, or
    (B)  (q_g1, q_g2, q_g3) = p(a_g, b_g),        a_g, b_g coprime quadratic forms,
with p = (a^2 + 2ab - b^2, a^2 + b^2, -a^2 + 2ab + b^2). Take two grid lines g, g' sharing the cell c0 and compare
the two expressions of q_c0. This leaves the systems below; the two remaining cells c' give "sum alpha q_b^2 is
the square of a binary quartic w_c'".

  AA  q_g = h p(t0, t1), q_g' = h' p(a', b'): gcd(h, h') = 1 (a common root is a base point), so h' = p_k(t0, t1),
      p_k'(a', b') = h = l1 l2, a' - s1 b' = lam l1, a' - s2 b' = mu l2, c_k' lam mu = 1.
  AB  q_g = h p(t0, t1), q_g' = p(a', b') with a', b' coprime quadratics: (a' - s1 b')(a' - s2 b') = (c_k / c_k') h p_k(t)
      / c_k, i.e. the four linear factors l1, l2, phi1, phi2 (p_k = c_k phi1 phi2) are distributed over the two
      factors in one of four ways (i) l1 l2 | phi1 phi2, (ii) phi1 phi2 | l1 l2, (iii) l1 phi1 | l2 phi2,
      (iv) l1 phi2 | l2 phi1, with lam mu = c_k / c_k'.
  BA  the same with g and g' exchanged.
  BB  q_g = p(a, b), q_g' = p(a', b'), all quadratic. Moving the two ramification points of t -> (a : b) to 0 and
      infinity makes a, b even (in t0^2, t1^2). Normal forms of A1 = a - r1 b, A2 = a - r2 b: (a) A1 = t0^2 - t1^2,
      A2 = kap (t0^2 - beta t1^2); (b) A1 = kap t0^2, A2 = t0^2 - t1^2; (c) A1 = t0^2, A2 = t1^2. The quartic
      c_k A1 A2 = c_k' (a' - s1 b')(a' - s2 b') splits its four linear factors as A1 | A2 (P0, both orders) or, in
      (a) with beta = delta^2, as (t0 - t1)(t0 - delta t1) | (t0 + t1)(t0 + delta t1) (P+). In P0 every q of g and g'
      is even in t0, so the map is birational only if some remaining w is odd: parities (even, odd), (odd, even),
      (odd, odd).

Exclusions (Rabinowitsch variable z) remove exactly the degenerate solutions: base points, dependent a', b',
non-coprime a', b'. Every remaining solution is a birational base-point-free map of degree 4: a rational normal
quartic (span P^4) or a rational quartic spanning a P^3 (Theorem LS-P3: only the nodal quartic on 7g).

Run:  .venv/bin/python search/linear-sections/quartics_p4.py modp P CONFIG...     (census over F_P, P = 1 mod 8)
      python search/linear-sections/quartics_p4.py exact CONFIG...               (exact over Q(zeta_8))
Results are appended to quartics_p4_<mode>_<configs>.jsonl (resumable).
"""
import json
import os
import subprocess
import sys
import tempfile

import sympy as sp

from ls_common import GRID_LINES, express, collinear, load_configs, HERE
from twisted_cubics import t0, t1, al, P, ROOTS, LEAD, reduce_a, oriented

SINGULAR = os.environ.get('SINGULAR', 'Singular')
CONFIGS = load_configs()


def pair_from(Q1, Q2, s1, s2):
    """a', b' with a' - s1 b' = Q1, a' - s2 b' = Q2."""
    dd = reduce_a((s2 - s1)**2)
    assert dd.is_Rational
    b = sp.expand((Q1 - Q2) * (s2 - s1) / dd)
    a = sp.expand(s1 * b + Q1)
    return reduce_a(a), reduce_a(b)


def lin(chart_letter, e):
    return (t0 + e * t1) if chart_letter == '1' else t1


def root_factor(chart_letter, e, rho):
    """Non-zero iff the root of lin(chart_letter, e) differs from t0/t1 = rho (always true for t1)."""
    return (e + rho) if chart_letter == '1' else sp.Integer(1)


def quartic(name, parity=None):
    cs = sp.symbols('%s_0:5' % name)
    mons = [t0**(4 - j) * t1**j for j in range(5)]
    if parity == 'E':
        idx = [0, 2, 4]
    elif parity == 'O':
        idx = [1, 3]
    else:
        idx = range(5)
    return sum(cs[j] * mons[j] for j in idx), [cs[j] for j in idx]


def finish(A, G, G2, q, extra_eqs, varlist, meta, parities=(None, None)):
    """Add the square conditions for the two remaining cells and yield the system."""
    g, g2 = set(G), set(G2)
    rest = [x for x in A if x not in g and x not in g2]
    basis = [G[0], G[2], next(x for x in G2 if x not in g)]
    assert not collinear(basis)
    eqs = list(extra_eqs)
    allw = []
    for ci, cp in enumerate(rest):
        coeff = express(cp, basis)
        w, ws = quartic('w%d' % ci, parities[ci])
        allw += ws
        q[cp] = w
        F = sp.expand(sum(coeff[j] * q[basis[j]]**2 for j in range(3)) - w**2)
        Pp = sp.Poly(F, t0, t1)
        for j in range(9):
            eqs.append(reduce_a(Pp.coeff_monomial(t0**(8 - j) * t1**j)))
    return meta, [e for e in eqs if e != 0], varlist + allw, q


def systems(A):
    gl = [g for g in GRID_LINES if set(g) <= set(A)]
    g, g2 = next((x, y) for x in gl for y in gl if x < y and set(x) & set(y))
    G, G2 = oriented(g), oriented(g2)
    c0 = (set(g) & set(g2)).pop()
    e1, e2, lam, mu, z, kap, beta, delta = sp.symbols('e1 e2 lam mu z kap beta delta')
    base_meta = {'grid_lines': [[list(x) for x in G], [list(x) for x in G2]], 'c0': list(c0)}

    def check_c0(q_a, q_b, subs):
        d = reduce_a(sp.expand(q_a - q_b))
        d = sp.expand(d.subs(subs))
        assert sp.simplify(d) == 0, d

    # ---------------------------------------------------------------- AA
    k, k2 = G.index(c0), G2.index(c0)
    s1, s2 = ROOTS[k2]
    for chart in ('11', '1t', 't1'):
        l1, l2 = lin(chart[0], e1), lin(chart[1], e2)
        h = sp.expand(l1 * l2)
        hp = P[k](t0, t1)
        a2, b2 = pair_from(lam * l1, mu * l2, s1, s2)
        q = {G[j]: sp.expand(h * P[j](t0, t1)) for j in range(3)}
        for j in range(3):
            if G2[j] != c0:
                q[G2[j]] = reduce_a(sp.expand(hp * P[j](a2, b2)))
        check_c0(hp * P[k2](a2, b2), q[c0], {mu: sp.Rational(1, LEAD[k2]) / lam})
        excl = sp.Integer(1)
        for ch, e in ((chart[0], e1), (chart[1], e2)):
            if ch == '1':
                excl *= P[k](-e, 1)
        if chart == '11':
            excl *= (e1 - e2)
        vl = [v for v, ch in ((e1, chart[0]), (e2, chart[1])) if ch == '1']
        eqs = [sp.expand(LEAD[k2] * lam * mu - 1), reduce_a(sp.expand(z * excl - 1))]
        meta = dict(base_meta, case='AA', chart=chart)
        yield finish(A, G, G2, q, eqs, vl + [lam, mu, z], meta)

    # ---------------------------------------------------------------- AB and BA
    for order, (Ga, Gb) in (('AB', (G, G2)), ('BA', (G2, G))):
        ka, kb = Ga.index(c0), Gb.index(c0)
        r1, r2 = ROOTS[ka]
        s1, s2 = ROOTS[kb]
        phi1, phi2 = t0 - r1 * t1, t0 - r2 * t1
        for sub in ('i', 'ii', 'iii', 'iv'):
            charts = ('11', '1t') if sub in ('i', 'ii') else ('11', '1t', 't1')
            for chart in charts:
                l1, l2 = lin(chart[0], e1), lin(chart[1], e2)
                h = sp.expand(l1 * l2)
                if sub == 'i':
                    Q1, Q2 = lam * h, mu * phi1 * phi2
                elif sub == 'ii':
                    Q1, Q2 = lam * phi1 * phi2, mu * h
                elif sub == 'iii':
                    Q1, Q2 = lam * l1 * phi1, mu * l2 * phi2
                else:
                    Q1, Q2 = lam * l1 * phi2, mu * l2 * phi1
                a2, b2 = pair_from(sp.expand(Q1), sp.expand(Q2), s1, s2)
                q = {Ga[j]: sp.expand(h * P[j](t0, t1)) for j in range(3)}
                for j in range(3):
                    if Gb[j] != c0:
                        q[Gb[j]] = reduce_a(sp.expand(P[j](a2, b2)))
                check_c0(P[kb](a2, b2), q[c0], {mu: sp.Rational(LEAD[ka], LEAD[kb]) / lam})
                excl = sp.Integer(1)
                if sub in ('i', 'ii'):
                    for ch, e in ((chart[0], e1), (chart[1], e2)):
                        if ch == '1':
                            excl *= P[ka](-e, 1)
                elif sub == 'iii':
                    excl *= root_factor(chart[0], e1, r2) * root_factor(chart[1], e2, r1)
                    if chart == '11':
                        excl *= (e1 - e2)
                else:
                    excl *= root_factor(chart[0], e1, r1) * root_factor(chart[1], e2, r2)
                    if chart == '11':
                        excl *= (e1 - e2)
                vl = [v for v, ch in ((e1, chart[0]), (e2, chart[1])) if ch == '1']
                eqs = [sp.expand(LEAD[kb] * lam * mu - LEAD[ka]), reduce_a(sp.expand(z * excl - 1))]
                meta = dict(base_meta, case=order, sub=sub, chart=chart)
                yield finish(A, Ga, Gb, q, eqs, vl + [lam, mu, z], meta)

    # ---------------------------------------------------------------- BB
    r1, r2 = ROOTS[k]
    s1, s2 = ROOTS[k2]
    forms = {
        'a': (t0**2 - t1**2, kap * (t0**2 - beta * t1**2), kap * (beta - 1), [kap, beta]),
        'b': (kap * t0**2, t0**2 - t1**2, kap, [kap]),
        'c': (t0**2, t1**2, sp.Integer(1), []),
    }
    for fname, (A1, A2, excl0, fvars) in forms.items():
        a, b = pair_from(A1, A2, r1, r2)
        parts = ['P0', 'P0s'] + (['P+'] if fname == 'a' else [])
        for part in parts:
            if part == 'P+':
                A2p = kap * (t0**2 - delta**2 * t1**2)
                a, b = pair_from(A1, A2p, r1, r2)
                Q1, Q2 = lam * (t0 - t1) * (t0 - delta * t1), mu * (t0 + t1) * (t0 + delta * t1)
                cond = sp.expand(LEAD[k2] * lam * mu - LEAD[k] * kap)
                excl = kap * delta * (delta**2 - 1)
                vars_ = [kap, delta]
                pars = [(None, None)]
            else:
                Q1, Q2 = (lam * A1, mu * A2) if part == 'P0' else (lam * A2, mu * A1)
                cond = sp.expand(LEAD[k2] * lam * mu - LEAD[k])
                excl = excl0
                vars_ = fvars
                pars = [('E', 'O'), ('O', 'E'), ('O', 'O')]
            a2, b2 = pair_from(sp.expand(Q1), sp.expand(Q2), s1, s2)
            q = {G[j]: reduce_a(sp.expand(P[j](a, b))) for j in range(3)}
            for j in range(3):
                if G2[j] != c0:
                    q[G2[j]] = reduce_a(sp.expand(P[j](a2, b2)))
            lead_ratio = sp.Rational(LEAD[k], LEAD[k2]) * (kap if part == 'P+' else 1)
            check_c0(P[k2](a2, b2), q[c0], {mu: lead_ratio / lam})
            for par in pars:
                eqs = [cond, reduce_a(sp.expand(z * excl - 1))]
                meta = dict(base_meta, case='BB', form=fname, part=part, parity=list(par))
                yield finish(A, G, G2, dict(q), eqs, vars_ + [lam, mu, z], meta, parities=par)


# ------------------------------------------------------------------------------ solving
def zeta8(p):
    g = sp.primitive_root(p)
    return pow(g, (p - 1) // 8, p)


def poly_str_modp(ex, p, z8, varlist):
    ex = sp.expand(ex.subs(al, z8))
    Pp = sp.Poly(ex, *varlist)
    terms = []
    for mon, cf in Pp.terms():
        cf = sp.Rational(cf)
        v = (cf.p * pow(cf.q, -1, p)) % p
        if v:
            mstr = '*'.join('%s^%d' % (varlist[i], e) for i, e in enumerate(mon) if e)
            terms.append('%d%s' % (v, ('*' + mstr) if mstr else ''))
    return '+'.join(terms) if terms else '0'


def poly_str_exact(ex, varlist):
    ex = sp.expand(ex)
    Pp = sp.Poly(ex, *varlist)
    den = 1
    for cf in Pp.coeffs():
        for term in sp.Add.make_args(sp.expand(cf)):
            den = sp.ilcm(den, sp.fraction(sp.Rational(term.as_coeff_Mul()[0]))[1])
    return str(sp.expand(ex * den)).replace('**', '^')


def solve(eqs, varlist, mode, p=None):
    if mode == 'modp':
        z8 = zeta8(p)
        ring = 'ring R = %d, (%s), dp;\n' % (p, ','.join(str(v) for v in varlist))
        body = ',\n'.join(poly_str_modp(e, p, z8, varlist) for e in eqs)
    else:
        ring = 'ring R = (0,a), (%s), dp;\nminpoly = a^4+1;\n' % ','.join(str(v) for v in varlist)
        body = ',\n'.join(poly_str_exact(e, varlist) for e in eqs)
    script = 'option(redSB);\n' + ring + 'ideal I = %s;\nideal J = std(I);\nint d = dim(J);\nprint(d);\n' % body
    script += 'if (d >= 0) { print(vdim(J)); print(J); }\nquit;\n'
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as fh:
        fh.write(script)
        fn = fh.name
    try:
        r = subprocess.run([SINGULAR, '-q', fn], capture_output=True, text=True, timeout=1500)
    finally:
        os.unlink(fn)
    out = r.stdout.split()
    return (int(out[0]) if out else None), r.stdout


def main():
    mode = sys.argv[1]
    p = int(sys.argv[2]) if mode == 'modp' else None
    names = sys.argv[3:] if mode == 'modp' else sys.argv[2:]
    fn = os.path.join(HERE, 'quartics_p4_%s_%s.jsonl' % (mode + (str(p) if p else ''), '_'.join(names)))
    done = set()
    if os.path.exists(fn):
        for line in open(fn):
            r = json.loads(line)
            done.add(r['key'])
    for name in names:
        for idx, (meta, eqs, varlist, q) in enumerate(systems(CONFIGS[name])):
            key = '%s:%d' % (name, idx)
            if key in done:
                continue
            dim, raw = solve(eqs, varlist, mode, p)
            rec = dict(meta, config=name, key=key, dim=dim, nvars=len(varlist), neqs=len(eqs),
                       raw=raw[:4000] if dim is not None and dim >= 0 else '')
            with open(fn, 'a') as fh:
                fh.write(json.dumps(rec) + '\n')
            print(key, meta.get('case'), meta.get('sub', meta.get('form', '')), meta.get('chart', meta.get('part', '')),
                  meta.get('parity', ''), 'dim', dim, flush=True)


if __name__ == '__main__':
    main()
