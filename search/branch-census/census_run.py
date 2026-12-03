"""Batch driver: run every pattern system for the given configurations and degrees.

    python census_run.py --degrees 1,2,3 --configs 7a,7b,...  --rawdir DIR [--timeout 120]

Writes DIR/<config>_d<degree>.jsonl (one record per pattern; resumable: patterns already
recorded with status ok are skipped) and DIR/<config>_d<degree>.counts.json (pattern counts).
Systems use the plane formulation over Q (characteristic 0) and print the generators of the
saturated ideal when it is not the unit ideal.
"""
import argparse
import json
import os
from collections import Counter

from arrangement import orbit_reps, name_of, cells_key
from patterns import enumerate_patterns, decode
from systems import solve, charts

ALL = ['7a', '7b', '7c', '7d', '7e', '7f', '7g', '7h', '8a', '8b', '8c']


def config_cells():
    out = {}
    for k in (6, 7, 8, 9):
        for A, _ in orbit_reps(k):
            out[name_of(A)] = A
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--degrees', default='1,2,3')
    ap.add_argument('--configs', default=','.join(ALL))
    ap.add_argument('--rawdir', required=True)
    ap.add_argument('--timeout', type=int, default=60, help='per system and strategy')
    ap.add_argument('--strategies', default='pin,rab,seq')
    ap.add_argument('--retry-timeouts', action='store_true')
    ap.add_argument('--verbose', action='store_true', help='one progress line per pattern')
    args = ap.parse_args()
    os.makedirs(args.rawdir, exist_ok=True)
    cells = config_cells()
    for d in [int(x) for x in args.degrees.split(',')]:
        for name in args.configs.split(','):
            A = cells[name]
            counts, reps = enumerate_patterns(A, d)
            base = os.path.join(args.rawdir, '%s_d%d' % (name, d))
            with open(base + '.counts.json', 'w') as fh:
                json.dump({'config': name, 'cells': cells_key(A), 'degree': d,
                           'counts': {'%s_b%d' % k: v for k, v in sorted(counts.items())},
                           'orbits_by_b': dict(sorted(Counter(len(r) for r in reps).items())),
                           'orbits': len(reps)}, fh)
            done = {}
            if os.path.exists(base + '.jsonl'):
                for line in open(base + '.jsonl'):
                    r = json.loads(line)
                    done[r['pattern']] = r
            fh = open(base + '.jsonl', 'a')
            for idx, key in enumerate(reps):
                prev = done.get(idx)
                if prev is not None and (prev['status'] == 'ok' or not args.retry_timeouts):
                    continue
                masks = [decode(c) for c in key]
                chart_list = charts(A, masks) if d >= 2 else [None]
                parts = []
                for ch in chart_list:
                    for strategy in args.strategies.split(','):
                        res, S, out = solve(A, d, masks, char=0, timeout=args.timeout, extract=True,
                                            formulation='plane', strategy=strategy, chart=ch)
                        res['strategy'] = strategy
                        if res['status'] == 'ok':
                            break
                    if ch is not None:
                        res['chart'] = [[list(c), j] for c, j in ch]
                    parts.append(res)
                if len(parts) == 1:
                    res = parts[0]
                else:
                    st = [p_['status'] for p_ in parts]
                    rs = [p_.get('result') for p_ in parts]
                    res = {'status': 'ok' if all(x == 'ok' for x in st) else
                           ('timeout' if 'timeout' in st else 'error'),
                           'seconds': round(sum(p_['seconds'] for p_ in parts), 2),
                           'charts': parts}
                    if res['status'] == 'ok':
                        res['result'] = 'nonempty' if 'nonempty' in rs else 'unit'
                rec = {'config': name, 'cells': cells_key(A), 'degree': d, 'pattern': idx,
                       'masks': [sorted(map(list, m)) for m in S.masks], 'b': len(masks), **res}
                fh.write(json.dumps(rec) + '\n')
                fh.flush()
                if args.verbose:
                    print(name, d, idx, len(masks), res['status'], res.get('result'), res['seconds'],
                          flush=True)
            fh.close()
            print(name, d, 'done', flush=True)


if __name__ == '__main__':
    main()
