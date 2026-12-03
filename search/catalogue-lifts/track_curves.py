"""Plane curves found by our own tracks, as input of run_catalogue.py (task 6).

From search/low-degree: the conics over Q of census_conics_sage.json (matrix M, conic
(m,S,D) M (m,S,D)^T = 0) with the (cell set, B, r, genus) they recorded, and the bicuspidal
quartic of their Theorem Q.  Writes track_curves.json.  Plain Python, seconds:
  .venv/bin/python -B search/catalogue-lifts/track_curves.py
"""
import json
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def conic_eq(M):
    a, d, e, _, b, f, _, _, c = [Fraction(x) for x in M]
    terms = [(a, 'm^2'), (b, 'S^2'), (c, 'D^2'), (2 * d, 'm*S'), (2 * e, 'm*D'), (2 * f, 'S*D')]
    return ' + '.join('(%s)*%s' % (v, mono) for v, mono in terms if v != 0)


def main():
    out = []
    path = os.path.join(ROOT, 'search/low-degree/census_conics_sage.json')
    if os.path.exists(path):
        recs = json.load(open(path))['records']
        seen = {}
        for r in recs:
            if r['conic_field_degree'] != 1:
                continue
            key = tuple(r['matrix'])
            if key not in seen:
                seen[key] = {'id': 'lowdeg-conic-%d' % len(seen), 'family': 'conic (search/low-degree)',
                             'equation': conic_eq(r['matrix']), 'omitted_cell': None,
                             'source': 'search/low-degree/census_conics_sage.json', 'their_records': []}
                out.append(seen[key])
            seen[key]['their_records'].append({'cells': r['cells'], 'B': r['B'], 'r': r['r'],
                                               'genus': r['genus'], 'kappa': r['kappa_classes']})
    out.append({'id': 'lowdeg-bicuspidal-quartic', 'family': 'quartic (search/low-degree Theorem Q)',
                'equation': '(m^2 + 4*m*S - 3*S^2 - D^2)^2 - 8*S^2*((m-S)^2 - D^2)',
                'omitted_cell': None, 'source': 'search/low-degree/REPORT.md',
                'their_records': [{'free_cells': [[0, 0], [1, 0]], 'genus': 1, 'kappa': [2, 3, 6]}]})
    json.dump({'curves': out}, open(os.path.join(HERE, 'track_curves.json'), 'w'), indent=1)
    print(len(out), 'curves')


if __name__ == '__main__':
    main()
