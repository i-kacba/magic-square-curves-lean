"""Assemble census.json and the summary tables of REPORT.md from the raw runs.

    python make_census.py RAWDIR EXTDIR CELL_LINES_JSON [--out census.json] [--tables tables.md]

RAWDIR holds <config>_d<d>.jsonl (+ .counts.json) from census_run.py and <config>_ell4.jsonl from
elliptic_run.py; EXTDIR holds the extract*.py analyses.  For every record the last run of each
pattern counts.  Bulky fields (ideal generators) are dropped.
"""
import argparse
import glob
import json
import os
from collections import Counter, defaultdict

from arrangement import NAMES, orbit_reps, name_of, cells_key, stabiliser, CELLS

CONFIGS = ['7a', '7b', '7c', '7d', '7e', '7f', '7g', '7h', '8a', '8b', '8c', '9a']


def last_by(path, key):
    out = {}
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            out[r[key]] = r
    return out


def config_table():
    rows = []
    for k in (7, 8, 9):
        for A, size in orbit_reps(k):
            rows.append({'name': name_of(A), 'k': k, 'cells': cells_key(A),
                         'released': [list(c) for c in CELLS if c not in A],
                         'orbit_size': size, 'stabiliser_order': len(stabiliser(A))})
    return sorted(rows, key=lambda r: r['name'])


def curve_entries(ext, degree):
    """Distinct plane curves found in one (config, degree) extraction file."""
    curves = {}
    other = []
    for rec in ext.values():
        for comp in rec.get('components', []):
            if comp.get('family_dim', 0) != 0 or rec.get('error') or comp.get('error'):
                other.append({'pattern': rec['pattern'], 'masks': rec['masks'],
                              'component': {k: v for k, v in comp.items() if k != 'gens_sample'}})
                continue
            for cv in comp.get('curves', []):
                s = cv['sample']
                if s['image_degree'] != degree or s['base_point_degree']:
                    other.append({'pattern': rec['pattern'], 'kind': 'not birational onto a curve of '
                                  'this degree (lower-degree curve)', 'image_degree': s['image_degree'],
                                  'base_point_degree': s['base_point_degree']})
                    continue
                key = cv['key']
                e = curves.setdefault(key, {
                    'equation': s.get('equation_over_Q', s.get('equation')),
                    'equation_defined_over_Q': 'equation_over_Q' in s,
                    'parametrisation_field': s['field'],
                    'parametrisation': s['map'],
                    'patterns': [],
                    'lift': cv.get('lift'),
                    'zero_cells': cv.get('zero_cells'),
                    'equal_cells': cv.get('equal_cells'),
                    'low_genus_cell_sets_k>=7': [x for x in cv.get('low_genus_cell_sets', [])
                                                 if len(x['cells']) >= 7]})
                if rec['pattern'] not in e['patterns']:
                    e['patterns'].append(rec['pattern'])
    return list(curves.values()), other


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rawdir')
    ap.add_argument('extdir')
    ap.add_argument('cell_lines')
    ap.add_argument('--out', default='census.json')
    ap.add_argument('--tables', default=None)
    ap.add_argument('--degrees', default='1,2,3,4,5', help='rational degrees to include')
    args = ap.parse_args()
    degrees = [int(x) for x in args.degrees.split(',')]
    runs = []
    table = []
    for name in CONFIGS:
        for d in degrees:
            base = os.path.join(args.rawdir, '%s_d%d' % (name, d))
            if not os.path.exists(base + '.jsonl'):
                continue
            counts = json.load(open(base + '.counts.json'))
            raw = last_by(base + '.jsonl', 'pattern')
            ext = last_by(os.path.join(args.extdir, '%s_d%d.jsonl' % (name, d)), 'pattern')
            status = Counter()
            open_patterns = []
            for p in range(counts['orbits']):
                r = raw.get(p)
                if r is None:
                    status['not run'] += 1
                    open_patterns.append({'pattern': p, 'reason': 'not run'})
                elif r['status'] != 'ok':
                    status[r['status']] += 1
                    open_patterns.append({'pattern': p, 'masks': r['masks'], 'reason': r['status'],
                                          'seconds': r['seconds']})
                else:
                    status[r['result']] += 1
            curves, other = curve_entries(ext, d)
            unresolved = [o for o in other if 'component' in o]
            complete = not open_patterns and not unresolved and \
                all(raw[p]['pattern'] in ext for p in raw if raw[p].get('result') == 'nonempty')
            runs.append({'config': name, 'cells': counts['cells'], 'degree': d, 'kind': 'rational',
                         'patterns': {'parity_before_symmetry': sum(v for k, v in counts['counts'].items()
                                                                     if k.startswith('parity')),
                                      'admissible_before_symmetry': sum(v for k, v in counts['counts'].items()
                                                                        if k.startswith('admissible')),
                                      'orbits': counts['orbits'], 'orbits_by_b': counts['orbits_by_b']},
                         'systems': dict(status), 'open_patterns': open_patterns,
                         'curves': curves, 'other_solutions': other, 'complete': complete})
            table.append((name, d, counts['orbits'], status.get('unit', 0), status.get('nonempty', 0),
                          len(open_patterns), len(curves), complete))
        ell = os.path.join(args.rawdir, '%s_ell4.jsonl' % name)
        if os.path.exists(ell):
            raw = last_by(ell, 'index')
            status = Counter(r['result'] if r['status'] == 'ok' else r['status'] for r in raw.values())
            nonempty = [{'index': r['index'], 'types': r['types']} for r in raw.values()
                        if r.get('result') == 'nonempty']
            exte = last_by(os.path.join(args.extdir, '%s_ell4.jsonl' % name), 'index')
            n = next(iter(raw.values()))['assignments'] if raw else 0
            runs.append({'config': name, 'degree': 4, 'kind': 'elliptic', 'type_assignments': n,
                         'systems': dict(status), 'nonempty': nonempty,
                         'solutions': list(exte.values()),
                         'complete': len(raw) == n and set(status) <= {'unit', 'nonempty'}})
    cell_lines = json.load(open(args.cell_lines)) if os.path.exists(args.cell_lines) else []
    out = {'description': 'Branch-pattern census of curves of geometric genus <= 1 on the seven-, '
                          'eight- and nine-square surfaces X_A, by plane degree (search/branch-census/REPORT.md). '
                          'Records are keyed by explicit cell lists (cell (i,j) carries m + i*S + j*D) and named '
                          'by surfaces/invariants/configurations.json.',
           'status': 'computer algebra (exact, Singular over Q) on top of written proofs (unrefereed)',
           'configurations': config_table(), 'runs': runs, 'cell_lines': cell_lines}
    with open(args.out, 'w') as fh:
        json.dump(out, fh, indent=1)
    if args.tables:
        with open(args.tables, 'w') as fh:
            fh.write('| config | degree | pattern orbits | unit ideal | non-empty | open | curves | complete |\n')
            fh.write('|---|---:|---:|---:|---:|---:|---:|---|\n')
            for row in table:
                fh.write('| %s | %d | %d | %d | %d | %d | %d | %s |\n' % row)


if __name__ == '__main__':
    main()
