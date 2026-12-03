"""Run the census systems for one cell set and one degree; print one JSON line per pattern.

    python run_degree.py --cells 9a --degree 3 [--char 0] [--timeout 60] [--out FILE]

--cells takes a configuration name (6a..9a) or an explicit list like "-1,-1;0,0;...".
"""
import argparse
import json
import sys

from arrangement import NAMES, orbit_reps, name_of, cells_key
from patterns import enumerate_patterns, decode, mask_code
from systems import solve


def cell_set(spec):
    for k in (6, 7, 8, 9):
        for A, _ in orbit_reps(k):
            if name_of(A) == spec:
                return A
    cells = [tuple(int(x) for x in part.split(',')) for part in spec.split(';')]
    return frozenset(cells)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cells', required=True)
    ap.add_argument('--degree', type=int, required=True)
    ap.add_argument('--char', type=int, default=0)
    ap.add_argument('--timeout', type=int, default=60)
    ap.add_argument('--only', type=str, default=None, help='comma list of pattern indices')
    ap.add_argument('--out', type=str, default=None)
    ap.add_argument('--formulation', choices=('root', 'plane'), default='root')
    ap.add_argument('--extract', action='store_true')
    ap.add_argument('--strategy', choices=('seq', 'rab'), default='seq')
    args = ap.parse_args()
    A = cell_set(args.cells)
    counts, reps = enumerate_patterns(A, args.degree)
    only = None if args.only is None else {int(x) for x in args.only.split(',')}
    fh = open(args.out, 'a') if args.out else sys.stdout
    for idx, key in enumerate(reps):
        if only is not None and idx not in only:
            continue
        masks = [decode(c) for c in key]
        res, S, out = solve(A, args.degree, masks, char=args.char, timeout=args.timeout,
                            extract=args.extract, formulation=args.formulation,
                            strategy=args.strategy)
        rec = {'config': name_of(A), 'cells': cells_key(A), 'degree': args.degree,
               'pattern': idx, 'masks': [sorted(map(list, m)) for m in S.masks],
               'b': len(masks), **res}
        fh.write(json.dumps(rec) + '\n')
        fh.flush()


if __name__ == '__main__':
    main()
