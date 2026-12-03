"""Quartics through a seed other than P0: the root formulation with leading coefficients (PART2.md, part B).

A *seed* is a rational point s of the plane, off the cell lines, at which the kept cells are squares
up to one common factor; a curve with a rational place over s has trivial classes (Theorem 3' of
seven/marks/PART4.md).  With that place at t = oo the kept cells restrict to

    F_c = l_c(s) * H_c * q_c^2,      H_c = prod_{j : c in e_j} (t - tau_j),   q_c monic,

the first two branch places at t = 0, 1.  Unknowns: the other places, the coefficients of the q_c and, for a
seed family, its parameter z:

    --seed S0        s = (1 : 0 : z)   (line S = 0; a seed iff 1 - z, 1, 1 + z are squares),  l_c(s) = 1 + j z
    --seed D0        s = (1 : z : 0)   (line D = 0),                                           l_c(s) = 1 + i z
    --seed bremner   s = (180625 : -41496 : -138600), the known board on the canonical 7b.

Equations: the coefficients of sum_c r_c F_c for the four linear relations among the kept cell forms,
and one Rabinowitsch equation 1 - T * (differences of the places) * (leading coefficients l_c(s)), i.e.
distinct places and a seed off the kept cell lines.  The standard basis over Q is computed by Singular's
modStd (modular, with its final verification), which is much faster here than the direct computation.
If it is {1}, no map has the pattern.  Otherwise the ideal is saturated by the 3 x 3 minors of the
coefficient matrix of (m, S, D) (image not a line).
For a seed family the system only says that the curve meets the line at the marked place, so its
solutions are ALL quartics with the pattern (each once per intersection point with the line); whether
an intersection point is a seed is read off afterwards.

Patterns: the degree-4 patterns of the two-line shape (X, X, Y, Y), X != Y pinned masks, that pass
Lemmas O1 and O2 (REPORT.md); for a seed on a line, patterns with both crossings on that line are
excluded (Bezout: 2 + 2 + 1 > 4).

For a non-empty zero-dimensional system the script prints, per associated prime over Q: its degree, the
minimal polynomial of z, and the factorised plane equation of the image in the chart (S/m, D/m).

Usage:  python search/origin/origin_seeds.py --seed S0 --out DIR [--configs 7a,7b] [--timeout 120]
            [--deadline SECONDS] [--patterns a:b] [--shape TT|TP|PP] [--char p]
            [--all-shapes] [--complement-of S0]
Records: DIR/<config>_seed<seed>.jsonl (resumable); with --char p the file name ends in _p<p>.
"""
import argparse
import json
import os
import re
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(os.path.dirname(HERE), 'branch-census')):
    if _p not in sys.path:
        sys.path.append(_p)

from arrangement import INDEX, cells_key, relation_basis, det3, form, crossing_points  # noqa: E402
from origin_patterns import config_cells, survivors, CONFIGS  # noqa: E402
from origin_census import order_masks, run_singular  # noqa: E402

BREMNER = (180625, -41496, -138600)        # the known board on the canonical 7b: released (-1,-1), (-1,0)


def leading(seed, c):
    if seed == 'S0':
        return '(1+(%d)*z)' % c[1]
    if seed == 'D0':
        return '(1+(%d)*z)' % c[0]
    if seed == 'bremner':
        return '(%d)' % (BREMNER[0] + c[0] * BREMNER[1] + c[1] * BREMNER[2])
    if seed == 'P0':
        return '1'
    raise ValueError(seed)


def two_line_patterns(A, seed, all_shapes=False):
    """Degree-4 patterns (X, X, Y, Y) with pinned X != Y passing O1, O2; with the verdict for the seed.
    With all_shapes: every degree-4 pattern passing O1, O2 (the complete census at the seed)."""
    A = frozenset(A)
    pts = crossing_points(A)
    out = []
    for rec in survivors(A, 4):
        masks = [frozenset(tuple(c) for c in m) for m in rec['masks']]
        cnt = Counter(masks)
        two_line = (len(masks) == 4 and len(cnt) == 2 and all(v == 2 for v in cnt.values())
                    and all(len(m) >= 2 for m in cnt))
        if rec['excluded'] in ('O1', 'O2'):
            continue
        if not two_line:
            if all_shapes:
                out.append({'index': rec['index'], 'masks': rec['masks'], 'excluded': None, 'shape': 'other'})
            continue
        pins = []
        for m in cnt:
            (p,) = [q for q, s in pts.items() if m <= s]
            pins.append(p)
        excl = None
        if seed == 'S0' and all(p[1] == 0 for p in pins):
            excl = 'both crossings on S = 0'
        if seed == 'D0' and all(p[2] == 0 for p in pins):
            excl = 'both crossings on D = 0'
        if seed == 'P0' and rec['excluded'] == 'O4':
            excl = 'O4'
        out.append({'index': rec['index'], 'masks': rec['masks'], 'excluded': excl})
    return out


def script(A, masks, seed, char=0, d=4):
    A = sorted(A)
    masks = order_masks(masks)
    b = len(masks)
    h = {c: sum(c in m for m in masks) for c in A}
    e = {c: (d - h[c]) // 2 for c in A}
    tau = ['0', '1'] + ['a%d' % j for j in range(2, b)]          # affine group: first two places at 0, 1
    var = ['a%d' % j for j in range(2, b)]
    family = seed in ('S0', 'D0')
    qv = {}
    for c in A:
        qv[c] = ['q%d_%d' % (INDEX[c], k) for k in range(1, e[c] + 1)]
        var += qv[c]
    allv = (['z'] if family else []) + var
    L = ['option(redSB);', 'LIB "elim.lib";', 'LIB "primdec.lib";', 'LIB "modstd.lib";',
         'ring R0=%d,(t,X,Y,T,%s),dp;' % (char, ','.join(allv)),
         'ideal E; poly G; matrix C; int i; int k; ideal K; ideal Kx;']
    for c in A:
        H = '*'.join('(t-%s)' % tau[j] if tau[j] != '0' else 't' for j, m in enumerate(masks) if c in m) or '1'
        q = '+'.join(['t^%d' % e[c]] + ['%s*t^%d' % (qv[c][k - 1], e[c] - k) for k in range(1, e[c] + 1)])
        L.append('poly F%d=%s*%s*(%s)^2;' % (INDEX[c], leading(seed, c), H, q))
    for rel in relation_basis(A):
        L.append('G=%s;' % '+'.join('(%d)*F%d' % (r, INDEX[c]) for c, r in sorted(rel.items())))
        L.append('C=coeffs(G,t); for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
    tri = None
    for x in range(len(A)):
        for y in range(x + 1, len(A)):
            for zz in range(y + 1, len(A)):
                if det3(form(A[x]), form(A[y]), form(A[zz])) != 0 and tri is None:
                    tri = (A[x], A[y], A[zz])
    import sympy as sp
    Minv = sp.Matrix([form(c) for c in tri]).inv()
    den = sp.ilcm(*[sp.Rational(v).q for v in Minv])
    for row, name in enumerate(('PM', 'PS', 'PD')):
        L.append('poly %s=%s;' % (name, '+'.join('(%d)*F%d' % (int(Minv[row, k] * den), INDEX[tri[k]])
                                                 for k in range(3))))
    L.append('matrix MM[3][%d];' % (d + 1))
    for row, name in enumerate(('PM', 'PS', 'PD')):
        L.append('C=coeffs(%s+t^%d,t); for(i=1;i<=%d;i++){MM[%d,i]=C[i,1];}' % (name, d + 1, d + 1, row + 1))
    L.append('ideal M0=minor(MM,3);')
    L.append('ring R=%d,(T,%s),dp;' % (char, ','.join(allv)))
    sat = (['a%d' % j for j in range(2, b)] + ['(a%d-1)' % j for j in range(2, b)]
           + ['(a%d-a%d)' % (i, j) for i in range(2, b) for j in range(i + 1, b)])
    if family:
        sat += ['(1+z)', '(1-z)']
    # Rabinowitsch factor up front: distinct places, seed off the kept cell lines
    L.append('ideal J=imap(R0,E); ideal M=imap(R0,M0); J=J+ideal(1-T*%s);' % ('*'.join(sat) or '1'))
    L.append('J=%s;' % ('modStd(J)' if char == 0 else 'std(J)'))
    L.append('if(size(J)==1 && deg(J[1])==0){print("RESULT unit");}')
    L.append('else{ print("STAGE1 dim="+string(dim(J)));')
    L.append(' J=sat(J,M); J=std(J);')
    L.append(' if(size(J)==1 && deg(J[1])==0){print("RESULT unit_after_line_saturation");}')
    L.append(' else{ print("RESULT dim="+string(dim(J)));')
    L.append('  if(dim(J)==0){ print("VDIM="+string(vdim(J)));')
    L.append('   list PL=minAssGTZ(J); ideal Pk; ideal Ez; poly prodv;')
    L.append('   for(k=1;k<=size(PL);k++){ Pk=std(PL[k]); print("PRIME "+string(k)+" deg="+string(vdim(Pk)));')
    if family:
        L.append('    prodv=T*%s; Ez=eliminate(Pk,prodv); print("ZPOLY "+string(Ez[1]));' % '*'.join(var))
    L.append('    setring R0; K=imap(R,Pk); K=K+ideal(X*PM-PS,Y*PM-PD); K=sat(K,ideal(PM));')
    L.append('    Kx=eliminate(K,t*T*%s); print("IMPLICIT "+string(factorize(Kx[1]))); setring R; }' % '*'.join(allv))
    L.append('  }')
    L.append(' }')
    L.append('}')
    L.append('quit;')
    return '\n'.join(L) + '\n'


def solve(A, masks, seed, char=0, timeout=120):
    status, out, secs = run_singular(script(A, masks, seed, char=char), timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char, 'seed': seed}
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-1500:]
        return res
    mres = re.search(r'RESULT (\S+)', out)
    if not mres:
        res['status'] = 'error'
        res['error'] = out[-1500:]
        return res
    word = mres.group(1)
    if word.startswith('dim='):
        res['result'] = 'nonempty'
        res['dim'] = int(word[4:])
        v = re.search(r'VDIM=(\d+)', out)
        if v:
            res['vdim'] = int(v.group(1))
        res['primes'] = []
        for blk in re.split(r'PRIME \d+ ', out)[1:]:
            pr = {'deg': int(re.match(r'deg=(\d+)', blk).group(1))}
            zp = re.search(r'ZPOLY (.*)', blk)
            if zp:
                pr['zpoly'] = zp.group(1).strip()
            im = re.search(r'IMPLICIT (.*?)(?=\nPRIME|\Z)', blk, re.S)
            if im:
                pr['implicit'] = ' '.join(im.group(1).split())
            res['primes'].append(pr)
    else:
        res['result'] = word
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', required=True, choices=['S0', 'D0', 'bremner', 'P0'])
    ap.add_argument('--configs', default=None)
    ap.add_argument('--out', required=True)
    ap.add_argument('--timeout', type=int, default=120)
    ap.add_argument('--patterns', default=None)
    ap.add_argument('--deadline', type=float, default=None)
    ap.add_argument('--retry', action='store_true')
    ap.add_argument('--shape', default=None, choices=['TT', 'TP', 'PP'],
                    help='only patterns whose two masks are triple+triple, triple+pair or pair+pair')
    ap.add_argument('--char', type=int, default=0, help='0 (exact, modStd) or a prime (triage, evidence only)')
    ap.add_argument('--all-shapes', action='store_true', help='every degree-4 pattern passing O1, O2')
    ap.add_argument('--complement-of', default=None, choices=['S0', 'D0'],
                    help='only the patterns excluded for that seed line (both crossings on it)')
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    cells = config_cells()
    configs = (args.configs or ('7b' if args.seed == 'bremner' else ','.join(CONFIGS))).split(',')
    t_start = time.monotonic()
    for name in configs:
        A = cells[name]
        recs = two_line_patterns(A, args.seed, all_shapes=args.all_shapes)
        if args.complement_of:
            keep = {r['index'] for r in two_line_patterns(A, args.complement_of) if r['excluded']}
            recs = [r for r in recs if r['index'] in keep]
        path = os.path.join(args.out, '%s_seed%s%s.jsonl' % (name, args.seed, '' if args.char == 0 else '_p%d' % args.char))
        done = {}
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                done[r['pattern']] = r
        fh = open(path, 'a')
        lo, hi = 0, 10 ** 9
        if args.patterns:
            a, b_ = args.patterns.split(':')
            lo, hi = int(a or 0), int(b_ or 10 ** 9)
        stats = Counter()
        for rec in recs:
            idx = rec['index']
            if not lo <= idx < hi:
                continue
            sizes = sorted({len(m) for m in rec['masks']})
            shape = rec.get('shape') or {(3,): 'TT', (2, 3): 'TP', (2,): 'PP'}[tuple(sizes)]
            if args.shape and shape != args.shape:
                continue
            base = {'config': name, 'shape': shape, 'cells': cells_key(A), 'pattern': idx, 'masks': rec['masks'], 'seed': args.seed}
            prev = done.get(idx)
            if prev is not None and (prev['status'] == 'ok' or not args.retry):
                stats[prev.get('result', prev['status'])] += 1
                continue
            if rec['excluded']:
                fh.write(json.dumps(dict(base, status='ok', result='excluded', reason=rec['excluded'])) + '\n')
                stats['excluded'] += 1
                continue
            if args.deadline is not None and time.monotonic() - t_start > args.deadline:
                print('deadline reached at', name, 'pattern', idx, flush=True)
                fh.close()
                return
            masks = [frozenset(tuple(c) for c in m) for m in rec['masks']]
            res = solve(A, masks, args.seed, char=args.char, timeout=args.timeout)
            fh.write(json.dumps(dict(base, **res)) + '\n')
            fh.flush()
            stats[res.get('result', res['status'])] += 1
            print(name, args.seed, idx, res['status'], res.get('result'), res.get('vdim'), res['seconds'], flush=True)
        fh.close()
        print('SUMMARY', name, args.seed, dict(stats), flush=True)


if __name__ == '__main__':
    main()
