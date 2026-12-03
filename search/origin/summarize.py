"""Merge the raw records of origin_census.py (plane formulation) and origin_roots.py (root formulation)
into census_origin.json and print the table of REPORT.md.

    python search/origin/summarize.py RAWDIR [RAWDIR ...]

RAWDIR holds <config>_d<degree>.jsonl (plane), <config>_d<degree>_roots.jsonl (roots) and
<config>_d<degree>_rab.jsonl (roots, saturation-free variant of origin_roots.py --rab).  The pattern
list and the exclusions O1, O2, O4 are recomputed from origin_patterns.survivors (deterministic), so
pattern indices are those of that enumeration.  A pattern is

  * empty      if one formulation proves it (plane: every chart is the unit ideal, possibly after removing
               maps into a line; roots: the saturated ideal is the unit ideal, likewise);
  * non-empty  if a formulation finds a zero- or positive-dimensional solution set off the lines;
  * not settled otherwise (time-out, error, not run).
The two formulations must never contradict each other (asserted).
"""
import glob
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
EMPTY = ('unit', 'unit_after_line_saturation')


def load(dirs, suffix):
    best = {}
    for raw in dirs:
        for path in sorted(glob.glob(os.path.join(raw, '*_d[0-9]%s.jsonl' % suffix))):
            for line in open(path):
                r = json.loads(line)
                if r.get('result') == 'excluded':
                    continue
                key = (r['config'], r['degree'], r['pattern'], json.dumps(r.get('chart')))
                old = best.get(key)
                if old is None or r['status'] == 'ok' or old['status'] != 'ok':
                    best[key] = r
    out = defaultdict(lambda: defaultdict(list))
    for (name, d, idx, ch), r in best.items():
        out[(d, name)][idx].append(r)
    return out


def verdict(rs, need):
    if any(r['status'] == 'ok' and r['result'] == 'nonempty' for r in rs):
        return 'nonempty'
    if len(rs) >= need and all(r['status'] == 'ok' and r['result'] in EMPTY for r in rs):
        return 'empty'
    return None


def main():
    sys.path.insert(0, HERE)
    from origin_patterns import config_cells, survivors
    plane = load(sys.argv[1:], '')
    roots = load(sys.argv[1:], '_roots')
    rab = load(sys.argv[1:], '_rab')
    cells = config_cells()
    out = {}
    rows = []
    for (d, name) in sorted(set(plane) | set(roots) | set(rab)):
        A = cells[name]
        c = Counter()
        settled, open_, excluded = [], [], defaultdict(list)
        pats = survivors(A, d)
        for rec in pats:
            idx = rec['index']
            if rec['excluded']:
                excluded[rec['excluded']].append(idx)
                continue
            vp = verdict(plane[(d, name)].get(idx, []), 3 if rec['b'] == 0 else 1)
            vr = verdict(roots[(d, name)].get(idx, []), 1)
            vb = verdict(rab[(d, name)].get(idx, []), 1)
            assert not ({'empty', 'nonempty'} <= {vp, vr, vb}), (name, d, idx)
            how = '+'.join(k for k, v in (('plane', vp), ('roots', vr), ('roots-rab', vb)) if v)
            if vr is None:
                vr = vb
            if 'nonempty' in (vp, vr):
                c['nonempty'] += 1
                open_.append({'pattern': idx, 'masks': rec['masks'], 'state': 'nonempty', 'found_by': how})
            elif 'empty' in (vp, vr):
                c['empty'] += 1
                c['both'] += vp == vr == 'empty'
                secs = sum(r['seconds'] for r in plane[(d, name)].get(idx, []) + roots[(d, name)].get(idx, [])
                           + rab[(d, name)].get(idx, []) if r['status'] == 'ok')
                settled.append([idx, rec['b'], rec['excess'], how, round(secs, 2)])
            else:
                c['open'] += 1
                rs = plane[(d, name)].get(idx, []) + roots[(d, name)].get(idx, []) + rab[(d, name)].get(idx, [])
                state = '/'.join(sorted({r['status'] for r in rs if r['status'] != 'ok'})) or 'not run'
                open_.append({'pattern': idx, 'masks': rec['masks'], 'b': rec['b'], 'excess': rec['excess'],
                              'state': state})
        out['%s_d%d' % (name, d)] = {
            'config': name, 'cells': [list(x) for x in sorted(A)], 'degree': d, 'pattern_orbits': len(pats),
            'excluded_O1': sorted(excluded.get('O1', [])), 'excluded_O2': sorted(excluded.get('O2', [])),
            'excluded_O4': sorted(excluded.get('O4', [])), 'empty': settled, 'not_empty_or_not_settled': open_}
        rows.append((d, name, len(pats), len(excluded.get('O1', [])), len(excluded.get('O2', [])),
                     len(excluded.get('O4', [])), c['empty'], c['both'], c['nonempty'], c['open']))
    with open(os.path.join(HERE, 'census_origin.json'), 'w') as fh:
        json.dump({'columns_empty': ['pattern', 'b', 'excess', 'proved by', 'seconds'], 'records': out},
                  fh, separators=(',', ':'))
    print('| degree | configuration | pattern orbits | O1 | O2 | O4 | system empty over Q | of these, by both '
          'formulations | non-empty | not settled |')
    print('|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|')
    tot = defaultdict(lambda: [0] * 8)
    for row in rows:
        print('| %d | `%s` | %d | %d | %d | %d | %d | %d | %d | %d |' % row)
        for k in range(8):
            tot[row[0]][k] += row[2 + k]
    for d in sorted(tot):
        print('| %d | all | %d | %d | %d | %d | %d | %d | %d | %d |' % tuple([d] + tot[d]))


if __name__ == '__main__':
    main()
