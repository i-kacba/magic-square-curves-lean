"""Replay of Theorem G1E: Lemma D check of the generic lower bounds from the exact local data of spec_run.py.

For each special point: every slope's data (contents; for each pair the centres, identified with their generic
formula in c, and the Newton chain of the union of supports) must equal the reference slope c = -2, and the number
of slopes must exceed the degree bound of Lemma D (234 / 467 / 538 / 305; also reported against the sharper
bounds that use the c-degree 192 of the minors: 192 / 425 / 496 / 263).

Usage: python3 check_spec.py SPECDIR [--csv=file.csv]"""
import json
import os
import sys
from fractions import Fraction as Fr

BOUND = {'x=0': 234, 'x=1': 234, 'x=-1': 234, 'infinity': 305, 'alpha=beta': 538, 'alpha=-beta': 538}
SHARP = {'x=0': 192, 'x=1': 192, 'x=-1': 192, 'infinity': 263, 'alpha=beta': 496, 'alpha=-beta': 496}


def label(point, cen, c):
    if cen.startswith('('):
        return 'curve' if cen == str(('curve', c, 5 - 2 * c)) else 'CURVE?' + cen
    if cen == 'inf':
        return 'inf'
    v = Fr(cen)
    if v in (0, 1, -1):
        return str(v)
    if point == 'alpha=beta' and v == Fr(5 * c - 6, c - 2):
        return 'tau'
    if point == 'alpha=-beta' and v == Fr(c + 4, 8 - 3 * c):
        return 'tau'
    if point == 'infinity' and v == c:
        return 'plain(u=c)'
    return 'UNEXPECTED ' + cen


def I(v):
    return None if v is None else int(v)


def signature(point, d, c):
    sig = [tuple(d['contents'])]
    for pr in ('01', '02'):
        cs = sorted((label(point, cen, c), I(tc), str([[int(a), int(b)] for a, b in ch] if ch else None))
                    for cen, mult, tc, ch in d[pr]['centres'])
        sig.append((pr, tuple(cs), tuple(map(tuple, d[pr]['nonlinear'])), int(d[pr]['lambda'])))
    return tuple(sig)


def main(spec, csv=None):
    recs = []
    for fn in os.listdir(spec):
        if fn.startswith('spec_') and fn.endswith('.json'):
            with open(os.path.join(spec, fn)) as fh:
                recs.append(json.load(fh))
    recs.sort(key=lambda r: r['index'])
    ref = next(r for r in recs if r['c'] == -2)
    print('slopes read: %d (indices %d..%d, max |c| %d); reference c = -2' % (
        len(recs), recs[0]['index'], recs[-1]['index'], max(abs(r['c']) for r in recs)))
    total = 0
    allok = True
    for point in ref['data']:
        rs = signature(point, ref['data'][point], -2)
        bad = [r['c'] for r in recs if signature(point, r['data'][point], r['c']) != rs]
        n = len(recs) - len(bad)
        need = BOUND.get(point, 467)
        sharp = SHARP.get(point, 425)
        lam = min(rs[1][3], rs[2][3])
        total += lam
        ok = not bad and n > need
        allok &= ok
        cen = '; '.join('%s:%s %s' % x for x in rs[1][1])
        print('%-12s contents %-12s lambda01/02 = %d/%d  centres(01) %s' % (point, rs[0], rs[1][3], rs[2][3], cen))
        print('%12s identical at %d slopes (need > %d; > %d with the sharp c-degree); differing: %s -> %s' % (
            '', n, need, sharp, bad[:10], 'OK' if ok else 'FAIL'))
    print('sum of generic lower bounds: %d; all points OK: %s' % (total, allok))
    print('time per slope: median %.1fs, max %.1fs' % (sorted(r['time'] for r in recs)[len(recs) // 2],
                                                       max(r['time'] for r in recs)))
    if csv:
        points = list(ref['data'])
        refsig = {pt: signature(pt, ref['data'][pt], -2) for pt in points}
        with open(csv, 'w') as fh:
            fh.write('index,c,' + ','.join(points) + ',identical_to_c=-2_at_all_points\n')
            for r in recs:
                lams, same = [], True
                for pt in points:
                    sg = signature(pt, r['data'][pt], r['c'])
                    lams.append('%d/%d' % (sg[1][3], sg[2][3]))
                    same &= sg == refsig[pt]
                fh.write('%d,%d,%s,%s\n' % (r['index'], r['c'], ','.join(lams), 'yes' if same else 'NO'))


if __name__ == '__main__':
    main(sys.argv[1], next((a.split('=', 1)[1] for a in sys.argv[2:] if a.startswith('--csv=')), None))
