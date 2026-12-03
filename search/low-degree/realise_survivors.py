"""Realise the surviving odd-place patterns of Theorem P by plane curves of degree d (PART3.md section 1).

The survivors (PATTERNS.md, patterns.json) are turned into branch-census masks: a crossing place
with odd set O is a mask O (pinned at its crossing when |O| >= 2); a singleton crossing place and a
free place are singleton masks (unpinned: a superset of the survivor condition).  For each degree d
with the right parity and passing the necessary conditions (P2), (P3) of the branch census, the exact
system of `search/branch-census/systems.py` (Lemma BC3) is built and solved in Singular over Q.
A unit ideal excludes every curve of degree d with that pattern; otherwise the solutions are kept
for extraction.

The branch-census modules are imported read-only from ../branch-census.

With --origin the curve must also pass through P_0 = (1:0:0) at a non-branch place (class OriginSystem):
there every relation constant is trivial, so a non-degenerate solution would carry infinitely many boards
when its lift has genus 0 or positive rank.

Run: SINGULAR=<Singular binary> python -I search/low-degree/realise_survivors.py --degree 6
     [--timeout 600] [--limit N] [--shard i/n] [--origin]
"""
import argparse
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BC = os.path.join(HERE, '..', 'branch-census')
sys.path.insert(0, BC)
from arrangement import crossing_points, form  # noqa: E402
from systems import PlaneSystem, run_singular, solve, charts  # noqa: E402


class OriginSystem(PlaneSystem):
    """The plane system plus: the curve passes through P_0 = (1:0:0) at a place t = z0 that is not a branch
    place: S(z0) = D(z0) = 0 and m(z0) = 1.  The last equation fixes the global scale (the system is
    homogeneous in the map coefficients), and a place with m(z0) != 0 there is not a branch place, since
    every cell equals m at P_0.  So by Lemma F every relation constant of such a curve is trivial.  For
    b = 2 the place is z0 = 1, which also removes the residual PGL_2 (no charts); for b = 3, 4 z0 is a
    new unknown."""

    def __init__(self, A, d, masks):
        PlaneSystem.__init__(self, A, d, masks)
        assert self.b >= 2
        self.z = '1' if self.b == 2 else 'z0'
        if self.z == 'z0':
            self.vars.append('z0')

    def at(self, name):
        return '(' + '+'.join('%s%d*%s^%d' % (name, k, self.z, k) if k else '%s0' % name
                              for k in range(self.d + 1)) + ')'

    def data(self):
        lines, principal, sats = PlaneSystem.data(self)
        lines.append('E=E+ideal(%s,%s,%s-1);' % (self.at('S'), self.at('D'), self.at('m')))
        return lines, principal, sats


def solve_origin(A, d, masks, timeout, strategy, char=0):
    S = OriginSystem(A, d, masks)
    status, out, secs = run_singular(S.singular_script(char=char, strategy=strategy), timeout=timeout)
    if status == 'error':
        # where `ulimit -v` is not supported (macOS) the shell prints a warning; the run itself is fine
        kept = '\n'.join(l for l in out.splitlines() if 'ulimit' not in l)
        if 'RESULT' in kept and '? ' not in kept:
            status, out = 'ok', kept
    res = {'status': status, 'seconds': round(secs, 2), 'nvars': len(S.vars), 'strategy': strategy, 'char': char}
    m = re.search(r'RESULT (\S+)', out) if status == 'ok' else None
    if status == 'ok' and not m:
        res['status'] = 'error'
    if m:
        res['result'] = 'unit' if m.group(1) == 'unit' else 'nonempty'
    if res['status'] == 'error':
        res['error'] = out[-2000:]
    return res, S


def parse_pattern(text):
    """'(1:1:0) odd (-1,-1) (-1,1); free odd (0,0)' -> list of frozensets of cells."""
    masks = []
    for part in text.split(';'):
        cells = [tuple(int(x) for x in m.split(',')) for m in re.findall(r'\((-?\d+,-?\d+)\)', part)]
        masks.append(frozenset(cells))
    return masks


def admissible(A, masks, d):
    """(P1) parity, (P2) contact, (P3) delta conditions of the branch census (Proposition BC2)."""
    h = {c: sum(c in m for m in masks) for c in A}
    if any((d - h[c]) % 2 or h[c] > d for c in A):
        return False
    pts = crossing_points(A)
    pin = []
    for m in masks:
        if len(m) >= 2:
            p = [q for q, s in pts.items() if m <= s]
            if len(p) != 1:
                return False
            pin.append(p[0])
        else:
            pin.append(None)
    for c in A:
        low = 0
        for m, p in zip(masks, pin):
            if c in m:
                low += 1
            elif p is not None and sum(x * y for x, y in zip(form(c), p)) == 0:
                low += 2
        if low > d:
            return False
    kp = {}
    for p in pin:
        if p is not None:
            kp[p] = kp.get(p, 0) + 1
    if sum(k * (k - 1) // 2 for k in kp.values()) > (d - 1) * (d - 2) // 2:
        return False
    return True


def survivors():
    data = json.load(open(os.path.join(HERE, 'patterns.json')))
    seen = {}
    for mode in ('crossing_only', 'one_free', 'two_free'):
        for name, rec in data[mode].items():
            A = frozenset(tuple(c) for c in rec['A'])
            for sv in rec['survivors']:
                masks = parse_pattern(sv['pattern'])
                key = (name, tuple(sorted(tuple(sorted(m)) for m in masks)))
                seen.setdefault(key, (name, A, masks, mode, sv['pattern']))
    return list(seen.values())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--degree', type=int, required=True)
    ap.add_argument('--timeout', type=int, default=600)
    ap.add_argument('--limit', type=int, default=None)
    ap.add_argument('--shard', type=str, default='0/1')
    ap.add_argument('--out', type=str, default=None)
    ap.add_argument('--extract', action='store_true')
    ap.add_argument('--mode', type=str, default=None, help='crossing_only, one_free or two_free')
    ap.add_argument('--formulation', choices=('plane', 'root'), default='plane')
    ap.add_argument('--only-patterns', type=str, default=None, help='file with pattern texts to rerun')
    ap.add_argument('--origin', action='store_true', help='require the curve to pass through P_0 = (1:0:0)')
    ap.add_argument('--char', type=int, default=0, help='characteristic for --origin (0: exact over Q)')
    ap.add_argument('--strategies', type=str, default='seq,rab', help='Singular strategies for --origin, in order')
    args = ap.parse_args()
    si, sn = [int(x) for x in args.shard.split('/')]
    todo = [s for s in survivors() if admissible(s[1], s[2], args.degree)
            and (args.mode is None or s[3] == args.mode)]
    if args.only_patterns:
        wanted = set(open(args.only_patterns).read().splitlines())
        todo = [s for s in todo if s[4] in wanted]
    todo = todo[si::sn]
    if args.limit:
        todo = todo[:args.limit]
    out = open(args.out or os.path.join(HERE, 'realise_d%d_%d.jsonl' % (args.degree, si)), 'a')
    print('degree', args.degree, 'systems', len(todo), flush=True)
    for name, A, masks, mode, text in todo:
        if args.origin:
            for strategy in args.strategies.split(','):
                res, S = solve_origin(A, args.degree, masks, args.timeout, strategy, args.char)
                if res['status'] == 'ok':
                    break
            verdict = res.get('result', res['status'])
            rec = {'config': name, 'degree': args.degree, 'mode': mode, 'pattern': text, 'origin': True,
                   'masks': [sorted(map(list, m)) for m in S.masks], 'verdict': verdict, **res}
            out.write(json.dumps(rec, default=str) + '\n')
            out.flush()
            print(name, mode, verdict, res['seconds'], res['nvars'], text[:90], flush=True)
            continue
        # plane formulation as in the branch census (image not in a line; charts for b = 2), both
        # strategies; a unit ideal in any chart/strategy combination is conclusive for that chart
        results = []
        chart_list = charts(A, masks) if (args.formulation == 'plane' and args.degree >= 2) else [None]
        for ch in chart_list:
            for strategy in ('seq', 'rab'):
                res, S, _ = solve(A, args.degree, masks, timeout=args.timeout, extract=args.extract,
                                  formulation=args.formulation, strategy=strategy, chart=ch)
                res['strategy'] = strategy
                res['chart'] = None if ch is None else [[list(c), j] for c, j in ch]
                if res['status'] == 'ok' or args.formulation == 'root':
                    break
            results.append(res)
        status = ('unit' if all(r.get('result') == 'unit' for r in results) else
                  'nonempty' if any(r.get('result') == 'nonempty' for r in results) else 'timeout')
        res = {'verdict': status, 'charts': results, 'nvars': results[0].get('nvars'),
               'seconds': sum(r.get('seconds', 0) for r in results), 'formulation': args.formulation}
        rec = {'config': name, 'degree': args.degree, 'mode': mode, 'pattern': text,
               'masks': [sorted(map(list, m)) for m in S.masks], **res}
        out.write(json.dumps(rec, default=str) + '\n')
        out.flush()
        print(name, mode, res['verdict'], round(res['seconds'], 1), res.get('nvars', ''), text[:90], flush=True)


if __name__ == '__main__':
    main()
