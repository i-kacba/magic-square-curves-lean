"""Merge the per-curve results of run_catalogue.py into lifts.json and curves_data.json.
Plain Python, seconds:
  LIFTS_CACHE=<cache dir> .venv/bin/python -B search/catalogue-lifts/merge.py
lifts.json keeps one compact record per (curve, cell set); the branch places of each record
are omitted there (they are the places of curves_data.json whose contact orders are not all of
one parity on the cell set).
"""
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.environ.get('LIFTS_CACHE', os.path.join(HERE, '.cache'))
KEEP = ('mask', 'k', 'k_div', 'b', 'genus', 'components', 'constants', 'field', 'k_Q')


def config_names():
    """Canonical configuration names (6a..6p, 7a..7h, 8a..8c, 9a) of surfaces/invariants."""
    root = os.path.dirname(os.path.dirname(HERE))
    path = os.path.join(root, 'surfaces/invariants/configurations.json')
    names = {}
    if os.path.exists(path):
        for c in json.load(open(path))['configurations']:
            for A in c['orbit']:
                names[tuple(sorted(map(tuple, A)))] = c['name']
    return names


def main():
    names = config_names()
    curves, records = [], []
    for path in glob.glob(os.path.join(CACHE, '*.json')):
        d = json.load(open(path))
        curves.append(d['curve'])
        for r in d['records']:
            r['curve'] = d['curve']['id']
            rec = {k: r[k] for k in KEEP if k in r}
            rec['config'] = names.get(tuple(sorted(map(tuple, r['cells']))), '9a' if r['n_cells'] == 9 else None)
            if r.get('vanishing_cells'):
                rec['vanishing_cells'] = r['vanishing_cells']
            if not rec['constants']:
                del rec['constants']
            rec['curve'] = r['curve']
            records.append(rec)
    curves.sort(key=lambda c: (c.get('degree', 99), c['id']))
    order = {c['id']: n for n, c in enumerate(curves)}
    records.sort(key=lambda r: (order[r['curve']], -r['mask'].count('X'), r['mask']))
    by_curve = {}
    for r in records:
        by_curve.setdefault(r.pop('curve'), []).append(r)
    json.dump({'cells': [[i, j] for i in (-1, 0, 1) for j in (-1, 0, 1)],
               'note': 'one record per (curve, cell set); mask = board picture of the cell set (X = square '
                       'required; board rows (1,0)(-1,-1)(0,1) / (-1,1)(0,0)(1,-1) / (0,-1)(1,1)(-1,0)); '
                       'config = name of its board orbit; images of a curve under the board group: relabel '
                       'cells (lift of g(C) to X_A = lift of C to X_{g^-1 A})',
               'g_B': {c['id']: c.get('g_B') for c in curves},
               'records': by_curve}, open(os.path.join(HERE, 'lifts.json'), 'w'), separators=(',', ':'))
    json.dump({'curves': curves}, open(os.path.join(HERE, 'curves_data.json'), 'w'), indent=1)
    ok = sum(1 for c in curves if c.get('status') == 'ok')
    print('curves', len(curves), 'computed', ok, 'records', len(records))


if __name__ == '__main__':
    main()
