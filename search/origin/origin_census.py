"""Exact pattern systems for rational plane curves through P0 = (1 : 0 : 0) with a rational branch.

Normalisation (REPORT.md, section 2).  The rational place over P0 is t = oo, so

    m = t^d + m_{d-1} t^{d-1} + ... + m_0,    S = S_{d-1} t^{d-1} + ...,    D = D_{d-1} t^{d-1} + ...

and every F_c = m + i S + j D (c = (i, j) kept) is monic of degree d.  The remaining affine group
t -> a t + b puts the first two branch places at t = 0, 1; the others are unknowns l, k.  For a
pattern (e_1, ..., e_b) of masks (search/branch-census/patterns.py):

    F_c = H_c * q_c^2,   H_c = prod_{j : c in e_j} (t - tau_j),   q_c monic of degree e_c = (d - h_c)/2.

Equations (ideal I over Q):
  * the remainder of F_c by H_c vanishes (h_c equations);
  * the monic quotient G_c of degree 2 e_c is a square: for e_c = 1 its discriminant; for e_c = 2 the
    two cubics g3^3 - 4 g2 g3 + 8 g1 and g2 g3^2 - 4 g2^2 + 2 g1 g3 + 16 g0, which for a monic
    quartic t^4 + g3 t^3 + ... are equivalent to "square" (they solve for g1, g0); for e_c = 3 the
    coefficients of G_c - (t^3 + a t^2 + b t + c)^2 with new unknowns a, b, c;
  * at a pinned place (mask of size >= 2, crossing point p): (m, S, D)(tau_j) = u_j p with a new
    unknown u_j, and G_c(tau_j) = 0 for the kept cells through p outside the mask (implied);
  * Rabinowitsch: 1 - T * (product of the differences of the branch places and of the u_j).
Maps whose image lies in a line (necessarily through P0) are removed exactly, in one of three modes:
  * free:  P0 and two pinned crossings are not collinear: no such map satisfies the system;
  * line:  all pinned crossings lie on one line a*S + b*D = 0 through P0: the image lies in a line iff
           a*S + b*D = 0, and the saturation by its coefficients is the unit ideal iff the ideal with
           the extra Rabinowitsch factor a*S_k + b*D_k is the unit ideal for every k ("parts");
  * nopin: no pinned place: saturation by the 2 x 2 minors of the coefficient matrix of (S, D).
If every part is the unit ideal (reduced standard basis {1} over Q), no curve has the pattern.
By Lemma O3 (REPORT.md) every remaining point is, for d <= 5, a birational base-point-free
parametrisation of a curve of degree d.

For b = 0 (d even) the affine group is fixed by charts: F_a(0) = 0 for the first kept cell a and
F_c(1) = 0 for one of the next three kept cells c (three charts; BC3' of search/branch-census).

Usage (from the repository root; SINGULAR = Singular 4.4.1 executable):
    python search/origin/origin_census.py --degree 4 --configs 7a,7b --out DIR [--timeout 120]
        [--patterns a:b] [--deadline SECONDS] [--char 0]
One JSON line per (pattern, chart) in DIR/<config>_d<degree>.jsonl; resumable.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(os.path.dirname(HERE), 'branch-census')):
    if _p not in sys.path:
        sys.path.append(_p)

from arrangement import INDEX, crossing_points, cells_key  # noqa: E402
from origin_patterns import config_cells, survivors, CONFIGS  # noqa: E402

SINGULAR = os.environ.get('SINGULAR', 'Singular')
TAU = ['0', '1', 'l', 'k']


def order_masks(masks):
    return sorted([frozenset(tuple(c) for c in m) for m in masks],
                  key=lambda m: (-len(m), sorted(INDEX[c] for c in m)))


def script(A, d, masks, chart=None, char=0, extract=False):
    A = sorted(A)
    masks = order_masks(masks)
    b = len(masks)
    assert b <= 4
    pts = crossing_points(A)
    pins = []
    for m in masks:
        if len(m) >= 2:
            (p,) = [q for q, s in pts.items() if m <= s]
            pins.append(p)
        else:
            pins.append(None)
    h = {c: sum(c in m for m in masks) for c in A}
    e = {c: (d - h[c]) // 2 for c in A}
    assert all((d - h[c]) % 2 == 0 and e[c] >= 0 for c in A)
    var = ['m%d' % k for k in range(d)] + ['S%d' % k for k in range(d)] + ['D%d' % k for k in range(d)]
    if b >= 3:
        var.append('l')
    if b >= 4:
        var.append('k')
    uvars = ['u%d' % j for j in range(b) if pins[j] is not None]
    var += uvars
    aux = []
    for c in A:
        if e[c] >= 3:
            aux += ['q%d_%d' % (INDEX[c], r) for r in range(e[c])]
    var += aux
    L = ['option(redSB);', 'LIB "elim.lib";',
         'ring R0=%d,(t,T,%s),(lp(1),dp(%d));' % (char, ','.join(var), len(var) + 1),
         'poly m=t^%d+%s;' % (d, '+'.join('m%d*t^%d' % (k, k) for k in range(d))),
         'poly S=%s;' % '+'.join('S%d*t^%d' % (k, k) for k in range(d)),
         'poly D=%s;' % '+'.join('D%d*t^%d' % (k, k) for k in range(d)),
         'ideal E; poly F; poly H; poly G; poly Rr; list Ld; matrix C; int i;']
    for c in A:
        i, j = c
        L.append('F=m+(%d)*S+(%d)*D;' % (i, j))
        facs = ['(t-%s)' % TAU[n] if TAU[n] != '0' else 't' for n, mk in enumerate(masks) if c in mk]
        if facs:
            L.append('H=%s;' % '*'.join(facs))
            L.append('Ld=division(F,H); G=Ld[1][1,1]; Rr=Ld[2][1];')
            L.append('C=coeffs(Rr,t); for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
        else:
            L.append('G=F;')
        ec = e[c]
        if ec == 1:
            L.append('C=coeffs(G+t^3,t); E=E+(C[2,1]^2-4*C[1,1]);')
        elif ec == 2:
            L.append('C=coeffs(G+t^5,t);')
            L.append('E=E+(C[4,1]^3-4*C[3,1]*C[4,1]+8*C[2,1]);')
            L.append('E=E+(C[3,1]*C[4,1]^2-4*C[3,1]^2+2*C[2,1]*C[4,1]+16*C[1,1]);')
        elif ec >= 3:
            q = 't^%d+%s' % (ec, '+'.join('q%d_%d*t^%d' % (INDEX[c], r, r) for r in range(ec)))
            L.append('G=G-(%s)^2;' % q)
            L.append('C=coeffs(G,t); for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
        # implied double roots at pinned places through which l_c passes
        for n, mk in enumerate(masks):
            p = pins[n]
            if p is None or c in mk:
                continue
            if p[0] + c[0] * p[1] + c[1] * p[2] == 0:
                L.append('F=m+(%d)*S+(%d)*D;' % (i, j))
                L.append('E=E+subst(F,t,%s)+subst(diff(F,t),t,%s);' % (TAU[n], TAU[n]))
    for n, p in enumerate(pins):
        if p is None:
            continue
        for name, pk in zip('mSD', p):
            L.append('E=E+(subst(%s,t,%s)-(%d)*u%d);' % (name, TAU[n], pk, n))
    for c, pos in (chart or []):
        L.append('E=E+subst(m+(%d)*S+(%d)*D,t,%s);' % (c[0], c[1], pos))
    prin = list(uvars)
    if b >= 3:
        prin += ['l', '(l-1)']
    if b >= 4:
        prin += ['k', '(k-1)', '(l-k)']
    prod = '*'.join(prin) if prin else '1'
    L.append('ring R=%d,(T,%s),dp;' % (char, ','.join(var)))
    L.append('ideal I0=imap(R0,E);')
    L.append('ideal I; int ii;')
    mode, line = line_mode(pins)
    dump = ('print("VARS="+varstr(basering)); print("GENS_BEGIN"); '
            'for(ii=1;ii<=size(I);ii++){print(string(I[ii]));} print("GENS_END");') if extract else ''
    if mode == 'line':
        # all pinned crossings lie on one line a*S + b*D = 0 through P0: the image lies in a line iff
        # a*S + b*D = 0 identically, and I : (lambda_0, ..., lambda_{d-1})^oo = (1) iff I : lambda_k^oo = (1)
        # for every coefficient lambda_k = a*S_k + b*D_k.
        L.append('print("MODE line");')
        for kk in range(d):
            lam = '((%d)*S%d+(%d)*D%d)' % (line[1], kk, line[2], kk)
            L.append('I=I0+ideal(1-T*%s*%s); I=std(I);' % (prod, lam))
            L.append('if(size(I)==1 && deg(I[1])==0){print("PART %d unit");}' % kk)
            L.append('else{print("PART %d dim="+string(dim(I))); %s}' % (kk, dump))
    else:
        L.append('print("MODE %s");' % mode)
        L.append('I=I0+ideal(1-T*%s); I=std(I);' % prod)
        L.append('if(size(I)==1 && deg(I[1])==0){print("PART 0 unit");}')
        if mode == 'free':
            L.append('else{print("PART 0 dim="+string(dim(I))); %s}' % dump)
        else:
            L.append('else{')
            L.append(' matrix MM[2][%d]=%s;' % (d, ','.join(['S%d' % k for k in range(d)] + ['D%d' % k for k in range(d)])))
            L.append(' print("STAGE1 dim="+string(dim(I)));')
            L.append(' I=sat(I,minor(MM,2)); I=std(I);')
            L.append(' if(size(I)==1 && deg(I[1])==0){print("PART 0 unit");}')
            L.append(' else{print("PART 0 dim="+string(dim(I))); %s}' % dump)
            L.append('}')
    L.append('quit;')
    return '\n'.join(L) + '\n'


def line_mode(pins):
    """How maps with image in a line (necessarily through P0) are excluded.
    'free': P0 and two pinned crossings are not collinear, so no such map satisfies the system;
    'line': all pinned crossings lie on one line (0 : a : b) through P0 (returned);
    'nopin': no pinned place; saturate by the 2 x 2 minors of the coefficients of (S, D)."""
    from arrangement import cross, primitive
    known = sorted({p for p in pins if p is not None})
    if not known:
        return 'nopin', None
    line = primitive(cross((1, 0, 0), known[0]))
    if all(sum(x * y for x, y in zip(line, p)) == 0 for p in known):
        return 'line', line
    return 'free', None


def charts_for(A, masks):
    A = sorted(A)
    if len(masks) == 0:
        return [[(A[0], '0'), (c2, '1')] for c2 in A[1:4]]
    return [None]


def _limit(memory_kb):
    def f():
        try:
            import resource
            resource.setrlimit(resource.RLIMIT_AS, (memory_kb * 1024, memory_kb * 1024))
        except Exception:
            pass
    return f


def run_singular(text, timeout=120, memory_kb=1500000):
    """Run a Singular script under nice with a time limit and (where the system supports it) a
    memory cap; returns (status, stdout, seconds).

    Singular is started with --cpus=1 in its own session, and the whole process group is killed when the
    run ends or times out: modStd (modstd.lib) otherwise forks one worker per core, and workers of a
    killed Singular survive as orphans."""
    import signal
    t0 = time.monotonic()
    cmd = ['nice', '-n', '19', SINGULAR, '--cpus=1', '-q', '--no-rc']
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                            env=env, start_new_session=True,
                            preexec_fn=_limit(memory_kb) if sys.platform.startswith('linux') else None)
    status = 'ok'
    try:
        out, err = proc.communicate(text, timeout=timeout)
    except subprocess.TimeoutExpired:
        status = 'timeout'
        out, err = '', ''
    finally:
        try:
            os.killpg(proc.pid, signal.SIGKILL)       # the group: Singular and any worker it forked
        except (ProcessLookupError, PermissionError):
            pass
        if status == 'timeout':
            try:
                proc.communicate(timeout=5)
            except Exception:
                pass
    secs = time.monotonic() - t0
    if status == 'timeout':
        return 'timeout', '', secs
    # Singular reports its own errors on stdout with "   ? "; a wrapper around the executable may write
    # unrelated notices to stderr, which are ignored when Singular exited normally
    if proc.returncode != 0 or '   ? ' in out:
        return 'error', out + err, secs
    return 'ok', out, secs


def solve(A, d, masks, chart=None, char=0, timeout=120, extract=True):
    status, out, secs = run_singular(script(A, d, masks, chart=chart, char=char, extract=extract), timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char}
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-1500:]
        return res
    parts = re.findall(r'PART (\d+) (\S+)', out)
    mode = re.search(r'MODE (\S+)', out)
    if not parts or not mode:
        res['status'] = 'error'
        res['error'] = out[-1500:]
        return res
    res['mode'] = mode.group(1)
    s1 = re.search(r'STAGE1 dim=(-?\d+)', out)
    if s1:
        res['stage1_dim'] = int(s1.group(1))
    if all(w == 'unit' for _, w in parts):
        res['result'] = 'unit_after_line_saturation' if s1 else 'unit'
        res['parts'] = len(parts)
    else:
        res['result'] = 'nonempty'
        res['dims'] = [[int(k), w] for k, w in parts]
        g = re.findall(r'GENS_BEGIN\n(.*?)GENS_END', out, re.S)
        v = re.search(r'VARS=(\S+)', out)
        if g and v:
            res['gens'] = [x.split() for x in g]
            res['vars'] = v.group(1).split(',')
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--degree', type=int, required=True)
    ap.add_argument('--configs', default=','.join(CONFIGS))
    ap.add_argument('--out', required=True)
    ap.add_argument('--timeout', type=int, default=120)
    ap.add_argument('--patterns', default=None, help='index range a:b of the pattern orbits')
    ap.add_argument('--deadline', type=float, default=None, help='seconds; no new system after it')
    ap.add_argument('--char', type=int, default=0)
    ap.add_argument('--retry', action='store_true', help='rerun systems recorded as timeout or error')
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    cells = config_cells()
    d = args.degree
    t_start = time.monotonic()
    for name in args.configs.split(','):
        A = cells[name]
        recs = survivors(A, d)
        path = os.path.join(args.out, '%s_d%d%s.jsonl' % (name, d, '' if args.char == 0 else '_p%d' % args.char))
        done = {}
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                done[(r['pattern'], json.dumps(r.get('chart')))] = r
        fh = open(path, 'a')
        lo, hi = 0, len(recs)
        if args.patterns:
            a, b_ = args.patterns.split(':')
            lo, hi = int(a or 0), min(int(b_ or len(recs)), len(recs))
        stats = {'unit': 0, 'unit_after_line_saturation': 0, 'nonempty': 0, 'excluded': 0, 'timeout': 0, 'error': 0}
        for rec in recs:
            idx = rec['index']
            if not lo <= idx < hi:
                continue
            masks = [frozenset(tuple(c) for c in m) for m in rec['masks']]
            base = {'config': name, 'cells': cells_key(A), 'degree': d, 'pattern': idx, 'masks': rec['masks'],
                    'b': rec['b'], 'excess': rec['excess']}
            if rec['excluded']:
                key = (idx, json.dumps(None))
                prev = done.get(key)
                if prev is None or prev.get('result') != 'excluded':
                    out = dict(base, chart=None, status='ok', result='excluded', reason=rec['excluded'], seconds=0.0)
                    fh.write(json.dumps(out) + '\n')
                stats['excluded'] += 1
                continue
            for ch in charts_for(A, masks):
                chj = None if ch is None else [[list(c), pos] for c, pos in ch]
                key = (idx, json.dumps(chj))
                prev = done.get(key)
                if prev is not None and (prev['status'] == 'ok' or not args.retry):
                    stats[prev.get('result', prev['status'])] = stats.get(prev.get('result', prev['status']), 0) + 1
                    continue
                if args.deadline is not None and time.monotonic() - t_start > args.deadline:
                    print('deadline reached at', name, 'pattern', idx, flush=True)
                    fh.close()
                    return
                res = solve(A, d, masks, chart=ch, char=args.char, timeout=args.timeout)
                out = dict(base, chart=chj, **res)
                fh.write(json.dumps(out) + '\n')
                fh.flush()
                stats[res.get('result', res['status'])] = stats.get(res.get('result', res['status']), 0) + 1
                print(name, d, idx, rec['b'], res['status'], res.get('result'), res['seconds'], flush=True)
        fh.close()
        print('SUMMARY', name, d, stats, flush=True)


if __name__ == '__main__':
    main()
