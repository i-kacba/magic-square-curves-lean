"""Second, independent formulation of the pattern systems through P0: unknown square roots.

With the rational place over P0 at t = oo every kept F_c is monic of degree d (origin_census.py), so

    F_c = prod_{j : c in e_j} (t - tau_j) * q_c^2,      q_c = t^e + q_{c,1} t^{e-1} + ... + q_{c,e}.

Unknowns: the branch places tau_j (tau_1 = 0 by a translation) and the coefficients q_{c,k}.
Equations: for every linear relation sum_c r_c l_c = 0 among the kept cell forms
(arrangement.relation_basis: 4 relations for seven cells), the coefficients of sum_c r_c F_c.
Giving tau_j weight 1 and q_{c,k} weight k, the ideal J is weighted homogeneous (t -> a t), so no
scale is fixed and the standard bases are homogeneous.

  1. J1 = J : (prod_{i<j} (tau_i - tau_j))^oo.  If J1 = (1): no map with distinct branch places.
  2. Otherwise J2 = J1 : M^oo, M = ideal of 2 x 2 minors of the coefficients of (F_a - F_c, F_b - F_c)
     for three non-collinear kept cells: removes the maps with image in a line (through P0).
     If J2 = (1): only such maps.  Otherwise the system is non-empty: generators are printed.
By Lemma O3 (REPORT.md) a point of V(J2) with t^d not dividing ... (d <= 5) is a birational
base-point-free parametrisation of a curve of degree d through P0 with this pattern.

For b = 0 no place fixes the translation; the chart is q_{a,1} = 0 for the first kept cell a
(sum of the roots of q_a at 0), which loses nothing.  For b >= 1 the first place is at 0.

Usage:  python search/origin/origin_roots.py --degree 4 --configs 7a --out DIR [--timeout 120]
            [--patterns a:b] [--only-open RAWDIR] [--deadline SECONDS] [--only-excluded O1]
Records go to DIR/<config>_d<degree>_roots.jsonl (resumable).
"""
import argparse
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(os.path.dirname(HERE), 'branch-census')):
    if _p not in sys.path:
        sys.path.append(_p)

from arrangement import INDEX, cells_key, relation_basis, det3, form  # noqa: E402
from origin_patterns import config_cells, survivors, CONFIGS  # noqa: E402
from origin_census import order_masks, run_singular  # noqa: E402


def script(A, d, masks, char=0):
    A = sorted(A)
    masks = order_masks(masks)
    b = len(masks)
    h = {c: sum(c in m for m in masks) for c in A}
    e = {c: (d - h[c]) // 2 for c in A}
    assert all((d - h[c]) % 2 == 0 and e[c] >= 0 for c in A)
    tau = ['0'] + ['a%d' % j for j in range(1, b)] if b else []
    var, wts = [], []
    for j in range(1, b):
        var.append('a%d' % j)
        wts.append(1)
    qv = {}
    for c in A:
        qv[c] = []
        for k in range(1, e[c] + 1):
            if b == 0 and c == A[0] and k == 1:
                qv[c].append('0')
                continue
            name = 'q%d_%d' % (INDEX[c], k)
            qv[c].append(name)
            var.append(name)
            wts.append(k)
    L = ['option(redSB);', 'LIB "elim.lib";',
         'ring R0=%d,(t,%s),dp;' % (char, ','.join(var)),
         'ideal E; poly G; matrix C; int i;']
    F = {}
    for c in A:
        H = '*'.join('(t-%s)' % tau[j] if tau[j] != '0' else 't' for j, m in enumerate(masks) if c in m) or '1'
        q = '+'.join(['t^%d' % e[c]] + ['%s*t^%d' % (qv[c][k - 1], e[c] - k) for k in range(1, e[c] + 1)])
        F[c] = '%s*(%s)^2' % (H, q)
        L.append('poly F%d=%s;' % (INDEX[c], F[c]))
    for rel in relation_basis(A):
        L.append('G=%s;' % '+'.join('(%d)*F%d' % (r, INDEX[c]) for c, r in sorted(rel.items())))
        L.append('C=coeffs(G,t); for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
    # three non-collinear kept cells for the line test
    tri = None
    for x in range(len(A)):
        for y in range(x + 1, len(A)):
            for z in range(y + 1, len(A)):
                if det3(form(A[x]), form(A[y]), form(A[z])) != 0:
                    tri = (A[x], A[y], A[z])
                    break
            if tri:
                break
        if tri:
            break
    L.append('matrix C1=coeffs(F%d-F%d+t^%d,t); matrix C2=coeffs(F%d-F%d+t^%d,t);'
             % (INDEX[tri[0]], INDEX[tri[2]], d, INDEX[tri[1]], INDEX[tri[2]], d))
    L.append('matrix MM[2][%d]; for(i=1;i<=%d;i++){MM[1,i]=C1[i,1]; MM[2,i]=C2[i,1];}' % (d, d))
    L.append('ideal M0=minor(MM,2);')
    L.append('ring R=%d,(%s),wp(%s);' % (char, ','.join(var), ','.join(map(str, wts))))
    L.append('ideal J=imap(R0,E); ideal M=imap(R0,M0); J=std(J);')
    dist = ['a%d' % j for j in range(1, b)] + ['(a%d-a%d)' % (i, j) for i in range(1, b) for j in range(i + 1, b)]
    L.append('print("STAGE0 dim="+string(dim(J)));')
    for f in dist:
        L.append('if(!(size(J)==1 && deg(J[1])==0)){J=sat(J,ideal(%s)); J=std(J);}' % f)
    L.append('if(size(J)==1 && deg(J[1])==0){print("RESULT unit");}')
    L.append('else{ print("STAGE1 dim="+string(dim(J)));')
    L.append(' J=sat(J,M); J=std(J);')
    L.append(' if(size(J)==1 && deg(J[1])==0){print("RESULT unit_after_line_saturation");}')
    L.append(' else{print("RESULT dim="+string(dim(J))); print("VARS="+varstr(basering)); print("GENS_BEGIN");'
             ' for(i=1;i<=size(J);i++){print(string(J[i]));} print("GENS_END");}')
    L.append('}')
    L.append('quit;')
    return '\n'.join(L) + '\n'


def script_rab(A, d, masks, char=0):
    """Variant for patterns whose pinned crossings all lie on one line a*S + b*D = 0 through P0 (or are
    not collinear with P0): no saturation.  For every coefficient lambda_k of V = a*S + b*D the ideal
    J + (1 - T * (differences of the places) * lambda_k) is computed (modStd over Q); the image lies in
    that line iff V = 0, so the pattern has no curve iff every part is the unit ideal."""
    import sympy as sp
    from arrangement import crossing_points
    from origin_census import line_mode
    A = sorted(A)
    om = order_masks(masks)
    pts = crossing_points(A)
    pins = []
    for mk in om:
        if len(mk) >= 2:
            (p,) = [q for q, s_ in pts.items() if mk <= s_]
            pins.append(p)
    mode, line = line_mode(pins)
    if mode == 'nopin':
        return None
    base = script(A, d, masks, char=char)
    head = base[:base.index('ring R=')]
    allv = re.search(r'ring R=%d,\((.*?)\),wp' % char, base).group(1)
    dist = re.findall(r'J=sat\(J,ideal\((.*?)\)\); J=std\(J\);\}', base)
    prod = '*'.join(dist) if dist else '1'
    std = 'modStd(J)' if char == 0 else 'std(J)'
    L = [head.rstrip('\n'), 'LIB "modstd.lib";']
    if mode == 'line':
        tri = None
        for x in range(len(A)):
            for y in range(x + 1, len(A)):
                for z in range(y + 1, len(A)):
                    if tri is None and det3(form(A[x]), form(A[y]), form(A[z])) != 0:
                        tri = (A[x], A[y], A[z])
        Minv = sp.Matrix([form(c) for c in tri]).inv()
        co = [line[1] * Minv[1, k] + line[2] * Minv[2, k] for k in range(3)]
        den = sp.ilcm(*[sp.Rational(c).q for c in co])
        L.append('poly VV=%s; matrix CV=coeffs(VV+t^%d,t);'
                 % ('+'.join('(%d)*F%d' % (int(c * den), INDEX[cc]) for c, cc in zip(co, tri)), d))
        L.append('ring R=%d,(T,%s),dp; ideal J0=imap(R0,E); matrix CVV=imap(R0,CV); ideal J; int k;' % (char, allv))
        L.append('print("MODE line");')
        L.append('for(k=1;k<=%d;k++){ J=J0+ideal(1-T*%s*CVV[k,1]); J=%s;' % (d, prod, std))
        L.append(' if(size(J)==1 && deg(J[1])==0){print("PART "+string(k)+" unit");}'
                 'else{print("PART "+string(k)+" dim="+string(dim(J)));} }')
    else:
        L.append('ring R=%d,(T,%s),dp; ideal J=imap(R0,E); J=J+ideal(1-T*%s); J=%s;' % (char, allv, prod, std))
        L.append('print("MODE free");')
        L.append('if(size(J)==1 && deg(J[1])==0){print("PART 1 unit");}else{print("PART 1 dim="+string(dim(J)));}')
    L.append('quit;')
    return '\n'.join(L) + '\n'


def solve_rab(A, d, masks, char=0, timeout=120):
    text = script_rab(A, d, masks, char=char)
    if text is None:
        return solve(A, d, masks, char=char, timeout=timeout)
    status, out, secs = run_singular(text, timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char, 'formulation': 'roots-rab'}
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-1500:]
        return res
    parts = re.findall(r'PART (\d+) (\S+)', out)
    if not parts:
        res['status'] = 'error'
        res['error'] = out[-1500:]
        return res
    res['mode'] = re.search(r'MODE (\S+)', out).group(1)
    if all(w == 'unit' for _, w in parts):
        res['result'] = 'unit'
        res['parts'] = len(parts)
    else:
        res['result'] = 'nonempty'
        res['dims'] = [[int(k), w] for k, w in parts]
    return res


def solve(A, d, masks, char=0, timeout=120):
    status, out, secs = run_singular(script(A, d, masks, char=char), timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char, 'formulation': 'roots'}
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-1500:]
        return res
    mres = re.search(r'RESULT (\S+)', out)
    if not mres:
        res['status'] = 'error'
        res['error'] = out[-1500:]
        return res
    for key in ('STAGE0', 'STAGE1'):
        s = re.search(key + r' dim=(-?\d+)', out)
        if s:
            res[key.lower() + '_dim'] = int(s.group(1))
    word = mres.group(1)
    if word.startswith('dim='):
        res['result'] = 'nonempty'
        res['dim'] = int(word[4:])
        g = re.search(r'GENS_BEGIN\n(.*?)GENS_END', out, re.S)
        v = re.search(r'VARS=(\S+)', out)
        if g and v:
            res['gens'] = g.group(1).split()
            res['vars'] = v.group(1).split(',')
    else:
        res['result'] = word
    return res


def open_patterns(rawdir, name, d):
    """Pattern indices of (name, d) without a settled record in the plane-formulation raw files."""
    path = os.path.join(rawdir, '%s_d%d.jsonl' % (name, d))
    ok = set()
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            if r['status'] == 'ok' and r.get('result') in ('unit', 'unit_after_line_saturation'):
                ok.add(r['pattern'])
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--degree', type=int, required=True)
    ap.add_argument('--configs', default=','.join(CONFIGS))
    ap.add_argument('--out', required=True)
    ap.add_argument('--timeout', type=int, default=120)
    ap.add_argument('--patterns', default=None)
    ap.add_argument('--only-open', default=None, help='raw directory of origin_census.py: skip patterns settled there')
    ap.add_argument('--deadline', type=float, default=None)
    ap.add_argument('--char', type=int, default=0)
    ap.add_argument('--retry', action='store_true')
    ap.add_argument('--rab', action='store_true',
                    help='Rabinowitsch variant without saturations (script_rab); records in *_rab.jsonl')
    ap.add_argument('--b', type=int, default=None, help='only patterns with this number of masks')
    ap.add_argument('--only-excluded', default=None,
                    help='control run: solve the patterns excluded by this lemma (O1, O2 or O4) instead of the kept ones')
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    cells = config_cells()
    d = args.degree
    t_start = time.monotonic()
    for name in args.configs.split(','):
        A = cells[name]
        recs = survivors(A, d)
        path = os.path.join(args.out, '%s_d%d_%s%s.jsonl' % (name, d, 'rab' if args.rab else 'roots',
                                                           '' if args.char == 0 else '_p%d' % args.char))
        done = {}
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                done[r['pattern']] = r
        settled = open_patterns(args.only_open, name, d) if args.only_open else set()
        fh = open(path, 'a')
        lo, hi = 0, len(recs)
        if args.patterns:
            a, b_ = args.patterns.split(':')
            lo, hi = int(a or 0), min(int(b_ or len(recs)), len(recs))
        stats = {}
        for rec in recs:
            idx = rec['index']
            if not lo <= idx < hi or idx in settled:
                continue
            if (rec['excluded'] != args.only_excluded) if args.only_excluded else bool(rec['excluded']):
                continue
            if args.b is not None and rec['b'] != args.b:
                continue
            prev = done.get(idx)
            if prev is not None and (prev['status'] == 'ok' or not args.retry):
                k = prev.get('result', prev['status'])
                stats[k] = stats.get(k, 0) + 1
                continue
            if args.deadline is not None and time.monotonic() - t_start > args.deadline:
                print('deadline reached at', name, 'pattern', idx, flush=True)
                fh.close()
                return
            masks = [frozenset(tuple(c) for c in m) for m in rec['masks']]
            res = (solve_rab if args.rab else solve)(A, d, masks, char=args.char, timeout=args.timeout)
            out = dict({'config': name, 'cells': cells_key(A), 'degree': d, 'pattern': idx, 'masks': rec['masks'],
                        'b': rec['b'], 'excess': rec['excess'], 'chart': None}, **res)
            fh.write(json.dumps(out) + '\n')
            fh.flush()
            k = res.get('result', res['status'])
            stats[k] = stats.get(k, 0) + 1
            print(name, d, idx, rec['b'], res['status'], res.get('result'), res['seconds'], flush=True)
        fh.close()
        print('SUMMARY', name, d, stats, flush=True)


if __name__ == '__main__':
    main()
