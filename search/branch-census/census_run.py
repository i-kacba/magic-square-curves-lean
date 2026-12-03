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
    ap.add_argument('--patterns', default=None, help='index range a:b of pattern orbits (batches)')
    ap.add_argument('--origin', action='store_true',
                    help='restricted systems: one parameter value maps to P0 = (1:0:0) (raw files *_o.jsonl)')
    ap.add_argument('--deadline', type=float, default=None,
                    help='seconds after which no new pattern is started (the batch stays resumable)')
    args = ap.parse_args()
    os.makedirs(args.rawdir, exist_ok=True)
    cells = config_cells()
    import time
    t_start = time.monotonic()
    for d in [int(x) for x in args.degrees.split(',')]:
        for name in args.configs.split(','):
            A = cells[name]
            counts, reps = enumerate_patterns(A, d)
            base = os.path.join(args.rawdir, '%s_d%d%s' % (name, d, '_o' if args.origin else ''))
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
            partial = False
            lo, hi = 0, len(reps)
            if args.patterns:
                a, b = args.patterns.split(':')
                lo, hi = int(a or 0), min(int(b or len(reps)), len(reps))
            for idx, key in enumerate(reps):
                if not lo <= idx < hi:
                    continue
                if args.deadline is not None and time.monotonic() - t_start > args.deadline:
                    print('deadline reached before pattern', idx, flush=True)
                    partial = True
                    break
                prev = done.get(idx)
                if prev is not None and (prev['status'] == 'ok' or not args.retry_timeouts):
                    continue
                masks = [decode(c) for c in key]
                pure = [c for c in A if not any(c in m for m in masks)]
                if d == 4 and len(pure) > 4:
                    # Lemma BC9: a rational plane quartic has at most four lines restricting to squares
                    rec = {'config': name, 'cells': cells_key(A), 'degree': d, 'pattern': idx,
                           'masks': [sorted(map(list, m)) for m in masks], 'b': len(masks),
                           'status': 'ok', 'result': 'excluded', 'reason': 'Lemma BC9 (%d pure cells)' % len(pure),
                           'seconds': 0.0}
                    fh.write(json.dumps(rec) + '\n')
                    fh.flush()
                    if args.verbose:
                        print(name, d, idx, len(masks), 'ok excluded BC9', flush=True)
                    continue
                if d == 4 and len(masks) == 0:
                    # no branch place: the conic-frame system (frame.py, Lemma BC8) instead of charts
                    import frame
                    res = frame.solve(A, timeout=args.timeout * 5)
                    rec = {'config': name, 'cells': cells_key(A), 'degree': d, 'pattern': idx,
                           'masks': [], 'b': 0, **res}
                    fh.write(json.dumps(rec) + '\n')
                    fh.flush()
                    if args.verbose:
                        print(name, d, idx, 0, res['status'], res.get('result'), res['seconds'], flush=True)
                    continue
                chart_list = charts(A, masks) if (d >= 2 and not args.origin) else [None]
                parts = []
                for ch in chart_list:
                    for strategy in args.strategies.split(','):
                        res, S, out = solve(A, d, masks, char=0, timeout=args.timeout, extract=True,
                                            formulation='plane', strategy=strategy, chart=ch,
                                            origin=args.origin)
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
                       'masks': [sorted(map(list, m)) for m in S.masks], 'b': len(masks),
                       'origin': bool(args.origin), **res}
                fh.write(json.dumps(rec) + '\n')
                fh.flush()
                if args.verbose:
                    print(name, d, idx, len(masks), res['status'], res.get('result'), res['seconds'],
                          flush=True)
            fh.close()
            print(name, d, 'partial' if partial else 'done', '%d:%d' % (lo, hi), flush=True)
            if partial:
                break


if __name__ == '__main__':
    main()
