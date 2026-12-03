"""Table of the seeded two-line census (PART2.md, part B) from the raw records of origin_seeds.py.

    python search/origin/seeds_summary.py SEED [--complement-of=S0] RAWDIR [RAWDIR ...]   (SEED = S0, D0 or bremner)

Per configuration and shape (TT, TP, PP = triple+triple, triple+pair, pair+pair): excluded (both crossings
on the seed line), empty over Q (exact), non-empty, undecided; for the undecided systems the verdict of a
run modulo a prime (files *_p<prime>.jsonl) is shown as evidence.  Writes seed_census_<SEED>.json.
"""
import glob
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.append(os.path.join(os.path.dirname(HERE), 'branch-census'))


def main():
    from origin_patterns import config_cells, CONFIGS
    from origin_seeds import two_line_patterns
    seed = sys.argv[1]
    args = sys.argv[2:]
    complement = None
    if args and args[0].startswith('--complement-of='):
        complement = args.pop(0).split('=')[1]
    exact, modp = {}, {}
    for raw in args:
        for path in sorted(glob.glob(os.path.join(raw, '*_seed%s*.jsonl' % seed))):
            tgt = modp if '_p' in os.path.basename(path).split('seed')[1] else exact
            for line in open(path):
                r = json.loads(line)
                if r.get('result') == 'excluded':
                    continue
                key = (r['config'], r['pattern'])
                old = tgt.get(key)
                if old is None or r['status'] == 'ok' or old['status'] != 'ok':
                    tgt[key] = r
    cells = config_cells()
    out = {}
    print('| configuration | shape | patterns | excluded (crossings on the line) | empty over Q | non-empty | undecided | of the undecided: empty mod p |')
    print('|---|---|---:|---:|---:|---:|---:|---:|')
    tot = Counter()
    for name in (['7b'] if seed == 'bremner' else CONFIGS):
        recs = two_line_patterns(cells[name], seed, all_shapes=(seed == 'bremner'))
        if complement:
            keep = {r['index'] for r in two_line_patterns(cells[name], complement) if r['excluded']}
            recs = [r for r in recs if r['index'] in keep]
        by = defaultdict(Counter)
        und = []
        for rec in recs:
            sizes = tuple(sorted({len(mk) for mk in rec['masks']}))
            shape = rec.get('shape') or {(3,): 'TT', (2, 3): 'TP', (2,): 'PP'}[sizes]
            c = by[shape]
            c['patterns'] += 1
            if rec['excluded']:
                c['excluded'] += 1
                continue
            r = exact.get((name, rec['index']))
            if r and r['status'] == 'ok' and r['result'] in ('unit', 'unit_after_line_saturation'):
                c['empty'] += 1
            elif r and r['status'] == 'ok' and r['result'] == 'nonempty':
                c['nonempty'] += 1
            else:
                c['undecided'] += 1
                mp = modp.get((name, rec['index']))
                ev = mp['result'] if mp and mp['status'] == 'ok' else None
                if ev in ('unit', 'unit_after_line_saturation'):
                    c['modp_empty'] += 1
                und.append({'pattern': rec['index'], 'masks': rec['masks'], 'shape': shape,
                            'state': (r or {}).get('status', 'not run'), 'mod_p': ev})
        out[name] = {'counts': {k: dict(v) for k, v in by.items()}, 'undecided': und}
        for shape in ('TT', 'TP', 'PP', 'other'):
            c = by[shape]
            if shape == 'other' and not c['patterns']:
                continue
            print('| `%s` | %s | %d | %d | %d | %d | %d | %d |' % (name, shape, c['patterns'], c['excluded'], c['empty'],
                                                             c['nonempty'], c['undecided'], c['modp_empty']))
            for k in ('patterns', 'excluded', 'empty', 'nonempty', 'undecided', 'modp_empty'):
                tot[(shape, k)] += c[k]
    for shape in ('TT', 'TP', 'PP', 'other'):
        if shape == 'other' and not tot[(shape, 'patterns')]:
            continue
        print('| **all** | **%s** | %d | %d | %d | %d | %d | %d |' % tuple(
            [shape] + [tot[(shape, k)] for k in ('patterns', 'excluded', 'empty', 'nonempty', 'undecided', 'modp_empty')]))
    with open(os.path.join(HERE, 'seed_census_%s%s.json' % (seed, '_complement' if complement else '')), 'w') as fh:
        json.dump(out, fh, separators=(',', ':'))


if __name__ == '__main__':
    main()
