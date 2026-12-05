"""Replay of Theorem G1E: exact local data (contents, centres, Newton chains, lambdas) at the 13 special points of the
pencil lines y = c (x - 2) + 5 for the good slopes number start, start + stride, ... below nslopes.

Usage: python3 spec_run.py OUTDIR start stride nslopes [cseed [stop]]
  e.g. python3 spec_run.py spec 0 1 560            (all 560 slopes, one process)
       python3 spec_run.py spec k 4 560            (k = 0..3: four processes sharing the work)
Slopes already present in OUTDIR are skipped, so runs can be restarted.  stride < 0 runs downwards to stop."""
import json
import os
import sys
import time

import localdata
import minors
import slopes


def compact(lb):
    out = {}
    for name, v in lb.items():
        d = {'contents': v['contents']}
        for pr, pv in v['pairs'].items():
            d[pr] = {'lambda': pv['lambda'], 'nonlinear': pv['nonlinear_gcd_factors'],
                     'centres': [[c['centre'], c['fibre_mult'], c['two_covol'], c['chain']] for c in pv['centres']]}
        out[name] = d
    return out


def main(argv):
    outdir, start, stride, n = argv[0], int(argv[1]), int(argv[2]), int(argv[3])
    cseed = int(argv[4]) if len(argv) > 4 else 8675309
    os.makedirs(outdir, exist_ok=True)
    sl = slopes.good_slopes(n)
    Cs = minors.my_C(seed=cseed)
    stop = int(argv[5]) if len(argv) > 5 else (n if stride > 0 else -1)
    for idx in range(start, stop, stride):
        c = sl[idx]
        fn = os.path.join(outdir, 'spec_%d.json' % c)
        if os.path.exists(fn):
            continue
        t0 = time.time()
        c1, c0 = c, 5 - 2 * c
        rows = minors.rows_on_line(c1, c0)
        UC = [minors.ucoeffs(M) for M in minors.minors(rows, Cs)]
        sp = minors.special_points(c1, c0)
        assert len(set(s for _, s in sp)) == 12
        lb = localdata.line_bounds(UC, c1, c0, sp)
        rec = {'index': idx, 'c': c, 'cseed': cseed, 'data': compact(lb), 'time': round(time.time() - t0, 1)}
        tmp = fn + '.tmp'
        with open(tmp, 'w') as fh:
            json.dump(rec, fh, default=str)
        os.replace(tmp, fn)
        print(idx, c, rec['time'], flush=True)


if __name__ == '__main__':
    main(sys.argv[1:])
