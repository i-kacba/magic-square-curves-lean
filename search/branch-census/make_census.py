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
    """Distinct plane curves found in one (config, degree) extraction file.
    ext: dict (pattern, chart key) -> extraction record."""
    curves = {}
    other = []
    for (pat, ck), rec in sorted(ext.items(), key=lambda kv: (kv[0][0], kv[0][1] or '')):
        if rec.get('error'):
            other.append({'pattern': pat, 'chart': rec.get('chart'), 'error': rec['error']})
            continue
        for comp in rec.get('components', []):
            if comp.get('family_dim', 0) != 0 or comp.get('error'):
                other.append({'pattern': pat, 'chart': rec.get('chart'), 'masks': rec['masks'],
                              'component': {k: v for k, v in comp.items() if k != 'gens_sample'}})
                continue
            for cv in comp.get('curves', []):
                s = cv['sample']
                if s['image_degree'] != degree or s['base_point_degree']:
                    other.append({'pattern': pat, 'chart': rec.get('chart'),
                                  'kind': 'not birational onto a curve of this degree (lower-degree curve)',
                                  'image_degree': s['image_degree'],
                                  'base_point_degree': s['base_point_degree']})
                    continue
                key = cv['key']
                e = curves.setdefault(key, {
                    'equation': s.get('equation_over_Q', s.get('equation')),
                    'equation_defined_over_Q': 'equation_over_Q' in s,
                    'equation_field': s.get('equation_field'),
                    'theorem_F_flag': s.get('theorem_F_flag'),
                    'parametrisation_field': s['field'],
                    'parametrisation': s['map'],
                    'patterns': [],
                    'lift': cv.get('lift'),
                    'zero_cells': cv.get('zero_cells'),
                    'equal_cells': cv.get('equal_cells'),
                    'low_genus_cell_sets_k>=7': [x for x in cv.get('low_genus_cell_sets', [])
                                                 if len(x['cells']) >= 7]})
                if pat not in e['patterns']:
                    e['patterns'].append(pat)
    return list(curves.values()), other


def required_extractions(raw):
    """(pattern, chart key) pairs whose system is non-empty and must be extracted."""
    from systems import chart_key
    req = []
    for p, r in raw.items():
        if r.get('result') != 'nonempty':
            continue
        if 'charts' in r:
            req += [(p, chart_key(c.get('chart'))) for c in r['charts'] if c.get('result') == 'nonempty']
        else:
            req.append((p, None))
    return req


def load_ext(path):
    from systems import chart_key
    out = {}
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            out[(r['pattern'], chart_key(r.get('chart')))] = r
    return out


def manifest(raw):
    """Compact per-pattern log: [pattern, mask codes, outcome, strategy, seconds, number of charts]."""
    from patterns import mask_code
    out = []
    for p in sorted(raw):
        r = raw[p]
        codes = [mask_code([tuple(c) for c in m]) for m in r['masks']]
        outcome = r.get('result') if r['status'] == 'ok' else r['status']
        out.append([p, codes, outcome, r.get('strategy') or r.get('formulation'), r['seconds'],
                    len(r.get('charts', [])) or 1])
    return out


def ranges(ps):
    """[[a, b], ...] half-open ranges covering the sorted integers ps."""
    out = []
    for p in sorted(ps):
        if out and out[-1][1] == p:
            out[-1][1] = p + 1
        else:
            out.append([p, p + 1])
    return out


def merged_batches(pattern_glob):
    """Last record per pattern over all batch directories matching the glob."""
    import glob as _glob
    raw = {}
    for path in sorted(_glob.glob(pattern_glob)):
        raw.update(last_by(path, 'pattern'))
    return raw


def bc9_account(name, d):
    """Pattern orbits of degree d and those excluded by Lemma BC9 (more than four pure cells)."""
    from patterns import enumerate_patterns, decode
    from census_run import config_cells
    A = config_cells()[name]
    _, reps = enumerate_patterns(A, d)
    excl = [i for i, k in enumerate(reps)
            if d == 4 and sum(1 for c in A if not any(c in decode(x) for x in k)) > 4]
    return len(reps), excl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rawdir')
    ap.add_argument('extdir')
    ap.add_argument('cell_lines')
    ap.add_argument('--out', default='census.json')
    ap.add_argument('--tables', default=None)
    ap.add_argument('--degrees', default='1,2,3,4,5', help='rational degrees to include')
    ap.add_argument('--origin-glob', default=None,
                    help='glob of the origin batch files, with {c} and {d} for configuration and degree')
    ap.add_argument('--unrestricted-glob', default=None,
                    help='glob of unrestricted batch files for the open degrees, with {c} and {d}')
    ap.add_argument('--status-degrees', default='4,5',
                    help='degrees whose unrestricted census is open: record BC9 exclusions and the rest')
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
            ext = load_ext(os.path.join(args.extdir, '%s_d%d.jsonl' % (name, d)))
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
            incomplete = []
            for key in required_extractions(raw):
                rec = ext.get(key)
                if rec is None:
                    incomplete.append({'pattern': key[0], 'chart': key[1], 'reason': 'not extracted'})
                elif rec.get('complete') is not True:
                    incomplete.append({'pattern': key[0], 'chart': key[1],
                                       'reason': rec.get('error') or 'unresolved component'})
            complete = not open_patterns and not incomplete
            if not complete:
                print('INCOMPLETE', name, d, 'open patterns:', [o['pattern'] for o in open_patterns][:50],
                      'incomplete extractions:', [(i['pattern'], i['chart']) for i in incomplete][:50])
            runs.append({'config': name, 'cells': counts['cells'], 'degree': d, 'kind': 'rational',
                         'patterns': {'parity_before_symmetry': sum(v for k, v in counts['counts'].items()
                                                                     if k.startswith('parity')),
                                      'admissible_before_symmetry': sum(v for k, v in counts['counts'].items()
                                                                        if k.startswith('admissible')),
                                      'orbits': counts['orbits'], 'orbits_by_b': counts['orbits_by_b']},
                         'systems': dict(status), 'open_patterns': open_patterns,
                         'incomplete_extractions': incomplete,
                         'curves': curves, 'other_solutions': other, 'complete': complete,
                         'manifest': manifest(raw)})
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
        for d in [int(x) for x in args.status_degrees.split(',') if x]:
            n, excl = bc9_account(name, d)
            done = merged_batches(args.unrestricted_glob.format(c=name, d=d)) if args.unrestricted_glob else {}
            done = {p: r for p, r in done.items() if p not in excl}
            ext = load_ext(os.path.join(args.extdir, '%s_d%d.jsonl' % (name, d)))
            curves, other = curve_entries({k: v for k, v in ext.items() if k[0] in done}, d)
            runs.append({'config': name, 'degree': d, 'kind': 'rational, unrestricted (open)',
                         'orbits': n, 'excluded_by_BC9': excl, 'computed': manifest(done),
                         'curves': curves, 'other_solutions': other,
                         'not_run_ranges': ranges([p for p in range(n) if p not in excl and p not in done]),
                         'complete': len(excl) + len(done) == n})
        if args.origin_glob:
            for d in (4, 5):
                raw = merged_batches(args.origin_glob.format(c=name, d=d))
                if not raw:
                    continue
                n, _ = bc9_account(name, d)
                ext = load_ext(os.path.join(args.extdir, '%s_d%d_o.jsonl' % (name, d)))
                status = Counter((r.get('result') if r['status'] == 'ok' else r['status']) for r in raw.values())
                status['not run'] = n - len(raw)
                curves, other = curve_entries(ext, d)
                open_p = sorted(p for p, r in raw.items() if r['status'] != 'ok')
                missing = [p for p in range(n) if p not in raw]
                incomplete = [k for k in required_extractions(raw) if ext.get(k, {}).get('complete') is not True]
                runs.append({'config': name, 'degree': d,
                             'kind': 'rational, restricted: one parameter value maps to P0 = (1:0:0)',
                             'orbits': n, 'systems': dict(status), 'timeouts': open_p,
                             'not_run_ranges': ranges(missing), 'incomplete_extractions': incomplete,
                             'curves': curves, 'other_solutions': other,
                             'complete': not open_p and not missing and not incomplete,
                             'manifest': manifest(raw)})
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
