"""Lifts of every catalogued curve to every k-square surface, k = 9, 8, 7, 6.

Input: prior/heights/curves.json (orbit representatives under the board group), the 60
non-cell lines through two crossings of the cell-line arrangement, and the special members
of the two even families (see families.py).  For a board symmetry g the lift of g(C) to X_A
is the lift of C to X_{g^-1 A}, so running every cell set on one representative covers all
images; records carry the board-orbit representative of A.

Output: one JSON file per curve in $LIFTS_CACHE (default: .cache in this folder); merge.py
turns them into lifts.json and curves_data.json.  Resumable (curves already done are skipped;
curves that hit the per-chart time cap are retried in other affine charts).  Run from the
repository root, under the shared limiter, as often as needed until every curve is done:
  LIFTS_TIME_CAP=240 LIFTS_CHARTS=0,2 sage-python -u \
      search/catalogue-lifts/run_catalogue.py
"""
import itertools
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lifts_core import (Curve, lift_record, CELLS, R3, cell_sets, act_poly, SYMS,  # noqa: E402
                        vector_cross, cell_coeffs, normalize_point, m_, S_, D_)
from sage.all import QQ, alarm, cancel_alarm, PolynomialRing  # noqa: E402
from cysignals.signals import AlarmInterrupt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TIME_CAP = int(os.environ.get('LIFTS_TIME_CAP', '900'))
CHARTS_TO_TRY = [int(x) for x in os.environ.get('LIFTS_CHARTS', '0,2,4').split(',')]


def canon_poly(F):
    """Canonical representative of the board orbit of the curve F = 0, and orbit size."""
    imgs = set()
    for g in SYMS:
        G = act_poly(g, F)
        G = G / G.lc()
        imgs.add(str(G))
    return min(imgs, key=lambda s: (len(s), s)), len(imgs)


def crossing_lines():
    """The non-cell lines through two crossings of the nine cell lines."""
    pts = set()
    for c1, c2 in itertools.combinations(CELLS, 2):
        pts.add(tuple(normalize_point(vector_cross(cell_coeffs(c1), cell_coeffs(c2)))))
    lines = set()
    for p, q in itertools.combinations(sorted(pts), 2):
        lines.add(tuple(normalize_point(vector_cross(p, q))))
    cell = {tuple(normalize_point(cell_coeffs(c))) for c in CELLS}
    return len(pts), sorted(lines - cell)


def catalogue():
    cat = json.load(open(os.path.join(ROOT, 'prior/heights/curves.json')))['curves']
    out = []
    for c in cat:
        if c.get('equation'):
            out.append({'id': c['id'], 'family': c['family'], 'equation': c['equation'],
                        'omitted_cell': c.get('omitted_cell'), 'source': 'curves.json'})
    npts, lines = crossing_lines()
    assert npts == 20 and len(lines) == 60, (npts, len(lines))
    for L in lines:
        F = L[0] * m_ + L[1] * S_ + L[2] * D_
        out.append({'id': 'xline(%d,%d,%d)' % L, 'family': 'line through two crossings',
                    'equation': str(F), 'omitted_cell': None, 'source': 'crossing lines'})
    for extra in ('family_members.json', 'track_curves.json') + tuple(filter(None, os.environ.get('LIFTS_EXTRA', '').split(','))):
        path = os.path.join(HERE, extra)
        if os.path.exists(path):
            for c in json.load(open(path))['curves']:
                out.append(c)
    return out


CACHE = os.environ.get('LIFTS_CACHE', os.path.join(HERE, '.cache'))


def main(argv):
    """argv: [--batch i/n] [ids...]; results go to one JSON file per curve in LIFTS_CACHE
    (merge.py builds lifts.json and curves_data.json from them)."""
    batch = None
    ids = [a for a in argv if not a.startswith('--') and '/' not in a]
    if '--batch' in argv:
        i, n = argv[argv.index('--batch') + 1].split('/')
        batch = (int(i), int(n))
    curves = catalogue()
    # dedupe by board orbit, keeping the first id and recording aliases
    seen = {}
    todo = []
    for c in curves:
        F = R3(c['equation'])
        key, orb = canon_poly(F)
        if key in seen:
            seen[key]['aliases'].append(c['id'])
            continue
        c = dict(c, aliases=[], canonical=key, orbit_size=orb)
        seen[key] = c
        todo.append(c)
    if ids:
        todo = [c for c in todo if c['id'] in ids]
    todo.sort(key=lambda c: (R3(c['equation']).degree(), c['id']))
    if batch:
        todo = [c for n, c in enumerate(todo) if n % batch[1] == batch[0]]
    os.makedirs(CACHE, exist_ok=True)
    sets = cell_sets()
    for c in todo:
        path = os.path.join(CACHE, c['id'].replace('/', '_') + '.json')
        if os.path.exists(path):
            st = json.load(open(path))['curve'].get('status', '')
            if not st.startswith('not computed'):
                continue
        records, cdata = [], []
        t0 = time.time()
        F = R3(c['equation'])
        entry = {k: c[k] for k in ('id', 'family', 'equation', 'omitted_cell', 'source',
                                    'aliases', 'orbit_size')}
        for k in ('parameter', 'multiplicity_in_member', 'their_records'):
            if k in c:
                entry[k] = c[k]
        entry['degree'] = int(F.degree())
        C, status = None, None
        for chart in CHARTS_TO_TRY:
            try:
                alarm(TIME_CAP)
                C = Curve(F, c['id'], chart=chart)
                recs = [lift_record(C, A) for A in sets]
                cancel_alarm()
                break
            except AlarmInterrupt:
                C, status = None, 'not computed: time cap %d s per chart, charts %s' % (TIME_CAP, CHARTS_TO_TRY)
                print('%-28s TIMEOUT (chart %d)' % (c['id'], chart), flush=True)
            except Exception as e:                       # report, do not hide
                cancel_alarm()
                C, status = None, 'error: %r' % (e,)
                print('%-28s ERROR %r' % (c['id'], e), flush=True)
                break
        if C is None:
            entry['status'] = status
            json.dump({'curve': entry, 'records': []}, open(path, 'w'), default=str)
            continue
        entry.update({'status': 'ok', 'g_B': C.genus, 'abs_irreducible_mod_p': C.abs_irred_prime,
                      'chart': C.chart, 'vanishing_cells': C.vanishing,
                      'nonsquare_cells': C.nonsquare_cells(),
                      'singular_orbits': [{k: v for k, v in o.items() if not k.startswith('_')}
                                          for o in C.singular_orbits],
                      'places': [dict(info, valuations=[info['valuations'][cc] for cc in CELLS])
                                 for info in C.place_info],
                      'seconds': round(time.time() - t0, 1)})
        cdata.append(entry)
        for r in recs:
            r['curve'] = c['id']
            records.append(r)
        mins = {n: min(r['genus'] for r in recs if r['n_cells'] == n) for n in (9, 8, 7, 6)}
        print('%-28s deg %2d g_B %d  min genus 9/8/7/6: %s  (%.1f s)' % (
            c['id'], F.degree(), C.genus, [mins[n] for n in (9, 8, 7, 6)], time.time() - t0),
            flush=True)
        json.dump({'curve': cdata[0], 'records': records}, open(path, 'w'), default=str)
    print('batch done')


if __name__ == '__main__':
    main(sys.argv[1:])
