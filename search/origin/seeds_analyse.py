"""Analysis of the plane curves found by origin_seeds.py (PART2.md, part B).

    python search/origin/seeds_analyse.py RAWDIR [RAWDIR ...]

For every non-empty record of the seed-family runs (files *_seedS0.jsonl, *_seedD0.jsonl) it collects the
plane images (equations in X = S/m, Y = D/m, over Q) with the marked points z on the line, and then, for
every image of degree 4 defined over Q:
  1. a rational parametrisation over Q (Sage, `Curve.rational_parameterization`; SAGE_PYTHON = Sage's python);
  2. the genus criterion of search/low-degree (lowdeg.analyze): odd places, B, r, genus of the lift, and the
     relation constants kappa (the lift is defined over Q iff all are squares);
  3. if all kappa are trivial: the tower of search/low-degree (curves_common.follow_up): a quartic model
     y^2 = q(x) of the lift, rational points, Jacobian, conductor, rank bounds (PARI ellrank), sample boards;
  4. the rational points of the curve on S = 0 and D = 0 and whether they are seeds (kept cells squares
     up to one common factor), and whether the curve passes through P0 or the known board.
Images of degree 2 are the conics of the conic census covered twice (not birational); they are listed only.
Writes seed_curves.json next to this file.
"""
import glob
import json
import os
import subprocess
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(os.path.dirname(HERE), 'branch-census'), os.path.join(os.path.dirname(HERE), 'low-degree')):
    if _p not in sys.path:
        sys.path.append(_p)

SAGE_PYTHON = os.environ.get('SAGE_PYTHON', 'sage-python')
X, Y, m, S, D = sp.symbols('X Y m S D')
BREMNER = (180625, -41496, -138600)

SAGE_CODE = r'''
import sys
from sage.all import QQ, PolynomialRing, ProjectiveSpace, Curve
R = PolynomialRing(QQ, 'S,D,m'); S, D, m = R.gens()
F = R(sys.argv[1])
P2 = ProjectiveSpace(R)
C = Curve(F, P2)
try:
    phi = C.rational_parameterization()
    pols = phi.defining_polynomials()
    print('PARAM', '|'.join(str(p) for p in pols), '|', ','.join(str(g) for g in pols[0].parent().gens()))
except Exception as e:
    print('NOPARAM', repr(e)[:300])
print('GENUS', C.geometric_genus())
'''


def parse_implicit(text):
    parts = text.split(',')
    n = len(parts) // 2
    out = []
    for f, e in zip(parts[:n], parts[n:]):
        p = sp.sympify(f.replace('^', '**'), locals={'X': X, 'Y': Y})
        if p.free_symbols:
            out.append(sp.Poly(p, X, Y))
    return out


def homog(p):
    d = p.total_degree()
    return sp.expand(sum(co * S ** a * D ** b * m ** (d - a - b) for (a, b), co in p.terms())), d


def main():
    from origin_patterns import config_cells
    cells = config_cells()
    found = {}
    for raw in sys.argv[1:]:
        for path in sorted(glob.glob(os.path.join(raw, '*_seed[SD]0.jsonl'))):
            for line in open(path):
                r = json.loads(line)
                if r.get('result') != 'nonempty':
                    continue
                for pr in r.get('primes', []):
                    if 'implicit' not in pr:
                        continue
                    for p in parse_implicit(pr['implicit']):
                        F, deg = homog(p)
                        lc = sp.Poly(F, m, S, D).LC()
                        F = sp.expand(F / lc)
                        key = (r['config'], str(F))
                        rec = found.setdefault(key, {'configuration': r['config'], 'equation': str(F) + ' = 0',
                                                     'degree': deg, 'patterns': [], 'marked': []})
                        if r['pattern'] not in rec['patterns']:
                            rec['patterns'].append(r['pattern'])
                            rec.setdefault('masks', r['masks'])
                        tag = '%s: %s' % (r['seed'], pr.get('zpoly'))
                        if tag not in rec['marked']:
                            rec['marked'].append(tag)
    import lowdeg
    import curves_common
    out = []
    for (name, Fs), rec in sorted(found.items()):
        A = sorted(cells[name])
        F = sp.sympify(Fs, locals={'m': m, 'S': S, 'D': D})
        rec['kept_cells'] = [list(c) for c in A]
        rec['through_P0'] = F.subs({m: 1, S: 0, D: 0}) == 0
        rec['through_known_board'] = (name == '7b' and F.subs(dict(zip((m, S, D), BREMNER))) == 0)
        # rational points on S = 0 and D = 0
        seeds = []
        for line_name, sub, other in (('S=0', {S: 0}, D), ('D=0', {D: 0}, S)):
            g = sp.Poly(F.subs(sub).subs(m, 1), other)
            for root in (sp.roots(g, other) if g.degree() > 0 else {}):
                if root.is_rational:
                    pt = {m: 1, S: 0, D: 0}
                    pt[other] = root
                    vals = [pt[m] + c[0] * pt[S] + c[1] * pt[D] for c in A]
                    ok = all(v != 0 for v in vals) and len({lowdeg.sqclass(sp.Rational(v)) for v in vals}) == 1
                    seeds.append({'line': line_name, 'point': [str(pt[m]), str(pt[S]), str(pt[D])],
                                  'kept_values': [str(v) for v in vals], 'is_seed': bool(ok)})
        rec['rational_points_on_S0_D0'] = seeds
        if rec['degree'] != 4:
            rec['note'] = 'image of degree %d: not a birational quartic (a census conic or a line covered twice)' % rec['degree']
            out.append(rec)
            continue
        res = subprocess.run([SAGE_PYTHON, '-c', SAGE_CODE, Fs.replace('**', '^')], text=True, capture_output=True)
        txt = res.stdout
        rec['geometric_genus'] = int(txt.split('GENUS')[1].split()[0]) if 'GENUS' in txt else None
        if 'PARAM' not in txt.split('GENUS')[0] or 'NOPARAM' in txt:
            rec['parametrisation'] = None
            rec['note'] = 'no rational parametrisation over Q found: ' + txt.strip()[:200]
            # a quartic that is irreducible over Q but splits into two conjugate conics is the image of a
            # conic over a quadratic field covered twice (conic census), not a birational quartic
            for dd in (-1, 2, -2, 3, -3, 6, -6, 5, -5, 7, -7):
                fl = sp.factor_list(F, extension=sp.sqrt(dd))[1]
                if len(fl) == 2 and all(sp.Poly(f, m, S, D).total_degree() == 2 for f, _ in fl):
                    rec['note'] = 'two conjugate conics over Q(sqrt(%d)), each covered twice: not a birational quartic' % dd
                    rec['splits_over'] = dd
                    rec['conics'] = [str(f) for f, _ in fl]
                    break
            out.append(rec)
            continue
        line = [l for l in txt.splitlines() if l.startswith('PARAM')][0][6:]
        pol_s, gens = line.rsplit('|', 1)
        g0, g1 = [x.strip() for x in gens.split(',')]
        loc = {g0: lowdeg.t, g1: lowdeg.u}
        pS, pD, pm = [sp.sympify(x.strip().replace('^', '**'), locals=loc) for x in pol_s.split('|')[:3]]
        param = (sp.expand(pm), sp.expand(pS), sp.expand(pD))
        assert sp.expand(F.subs({m: param[0], S: param[1], D: param[2]})) == 0
        rec['parametrisation'] = [str(sp.factor(p)) for p in param]
        an = lowdeg.analyze(param, A)
        rec['cells_along_curve'] = {'%d,%d' % c: str(sp.factor(v)) for c, v in lowdeg.cell_values(param).items()}
        for k in ('r', 'B', 'genus', 'components', 'relations', 'field_generators', 'components_over_Q', 'branch_places'):
            rec[k] = an.get(k)
        if an.get('components_over_Q') and an.get('genus', 9) <= 1:
            try:
                fu = curves_common.follow_up(param, A, an, nsamples=12, height=1000)
                rec['follow_up'] = json.loads(json.dumps(fu, default=str))
                g1 = fu.get('genus_one')
                if g1 and g1.get('jacobian_ainvs'):
                    # second, independent rank computation: the analytic rank
                    E = lowdeg.pari.ellinit([int(a) for a in g1['jacobian_ainvs']])
                    rec['analytic_rank'] = int(lowdeg.pari.ellanalyticrank(E)[0])
            except Exception as e:          # keep the record, flag the failure
                rec['follow_up_error'] = repr(e)[:300]
        out.append(rec)
        print(name, rec['patterns'], 'deg', rec['degree'], 'B', rec.get('B'), 'r', rec.get('r'), 'genus', rec.get('genus'),
              'classes', rec.get('field_generators'), 'P0' if rec['through_P0'] else '',
              (rec.get('follow_up') or {}).get('tower'), ((rec.get('follow_up') or {}).get('genus_one') or {}).get('rank'),
              flush=True)
    with open(os.path.join(HERE, 'seed_curves.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print()
    print('| configuration | pattern orbit | image | through P0 | odd places | classes | lift | seeds on S = 0, D = 0 |')
    print('|---|---|---|---|---|---|---|---|')
    for rec in out:
        if rec['degree'] != 4 or rec.get('splits_over') is not None:
            img = ('two conjugate conics over Q(sqrt %s), covered twice' % rec['splits_over']
                   if rec.get('splits_over') is not None else 'degree %d (covered twice)' % rec['degree'])
            print('| `%s` | %s | %s | %s | | | not a birational quartic | |'
                  % (rec['configuration'], rec['patterns'], img, 'yes' if rec['through_P0'] else 'no'))
            continue
        g1 = (rec.get('follow_up') or {}).get('genus_one') or {}
        lift = 'genus %s' % rec.get('genus')
        if rec.get('field_generators'):
            lift += ', components over Q(sqrt of %s) only' % ', '.join(str(k) for k in rec['field_generators'])
        elif g1:
            lift += ', over Q; Jacobian %s, conductor %s, torsion %s, rank bounds %s, analytic rank %s; %d rational points found' % (
                g1.get('jacobian_ainvs'), g1.get('conductor'), g1.get('torsion'), g1.get('rank_bounds'),
                rec.get('analytic_rank'), len(g1.get('points') or []) + (2 if g1.get('points_at_infinity') else 0))
        seeds = [x['point'] for x in rec['rational_points_on_S0_D0'] if x['is_seed']]
        print('| `%s` | %s | quartic | %s | %s | %s | %s | %s |'
              % (rec['configuration'], rec['patterns'], 'yes' if rec['through_P0'] else 'no',
                 '; '.join(rec.get('branch_places') or []) or '(no parametrisation over Q)',
                 'trivial' if rec.get('components_over_Q') else rec.get('field_generators', '?'), lift,
                 seeds if seeds else 'none'))


if __name__ == '__main__':
    main()
