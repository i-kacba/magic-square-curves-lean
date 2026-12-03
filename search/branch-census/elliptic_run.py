"""Batch driver for the elliptic quartic systems (elliptic.py).

    python elliptic_run.py --configs 7a,...,8c --rawdir DIR [--timeout 120]

Writes DIR/<config>_ell4.jsonl (one record per type assignment, resumable).
"""
import argparse
import json
import os

from arrangement import cells_key
from census_run import ALL, config_cells
from elliptic import assignments, solve_plane as solve


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--configs', default=','.join(ALL))
    ap.add_argument('--rawdir', required=True)
    ap.add_argument('--timeout', type=int, default=300)
    ap.add_argument('--retry-timeouts', action='store_true')
    args = ap.parse_args()
    os.makedirs(args.rawdir, exist_ok=True)
    cells = config_cells()
    for name in args.configs.split(','):
        A = cells[name]
        asg = assignments(A)
        path = os.path.join(args.rawdir, '%s_ell4.jsonl' % name)
        done = {}
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                done[r['index']] = r
        fh = open(path, 'a')
        for idx, types in enumerate(asg):
            prev = done.get(idx)
            if prev is not None and (prev['status'] == 'ok' or not args.retry_timeouts):
                continue
            res = solve(A, types, timeout=args.timeout)
            rec = {'config': name, 'cells': cells_key(A), 'degree': 4, 'kind': 'elliptic',
                   'index': idx, 'types': list(types), 'assignments': len(asg), **res}
            fh.write(json.dumps(rec) + '\n')
            fh.flush()
        fh.close()
        print(name, 'elliptic done', len(asg), flush=True)


if __name__ == '__main__':
    main()
