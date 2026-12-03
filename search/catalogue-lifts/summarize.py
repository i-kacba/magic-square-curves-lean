"""Tables of REPORT.md from lifts.json and curves_data.json (plain Python, seconds):
  .venv/bin/python -B search/catalogue-lifts/summarize.py > search/catalogue-lifts/summary.txt
Sections: least genus per curve and cell-set size; the quartics with exactly one non-square cell
on the eight-cell set without it; all lifts of genus <= 1 on seven or more cells; near misses
(genus 2..5 on seven cells); least genus of a lift defined over Q.
"""
import collections
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
# degenerate lines: the nine cell lines and the equal-entries lines through (1:0:0)
DEGENERATE_LINES = {(0, 1, 0), (0, 0, 1), (0, 1, -1), (0, 1, 1), (0, 1, -2), (0, 1, 2), (0, 2, -1),
                    (0, 2, 1)} | {(1, i, j) for i, j in CELLS}


def line_vector(eq):
    import re
    coeff = {'m': 0, 'S': 0, 'D': 0}
    for sign, num, var in re.findall(r'([+-]?)\s*(\d*)\*?([mSD])', eq.replace(' ', '')):
        coeff[var] = (-1 if sign == '-' else 1) * (int(num) if num else 1)
    v = [coeff['m'], coeff['S'], coeff['D']]
    for x in v:
        if x:
            if x < 0:
                v = [-y for y in v]
            break
    from math import gcd
    g = gcd(gcd(abs(v[0]), abs(v[1])), abs(v[2]))
    return tuple(x // g for x in v)


SYMS = [(perm, sg) for perm in ((0, 1), (1, 0)) for sg in ((1, 1), (1, -1), (-1, 1), (-1, -1))]


def act_cell(g, c):
    perm, sg = g
    return (sg[0] * c[perm[0]], sg[1] * c[perm[1]])


def stabiliser(eq):
    """Board symmetries g with F(m, g(S, D)) proportional to F (exact, SymPy)."""
    import sympy as sp
    m, S, D = sp.symbols('m S D')
    F = sp.Poly(sp.sympify(eq.replace('^', '**'), locals={'m': m, 'S': S, 'D': D}), m, S, D)
    out = []
    for g in SYMS:
        perm, sg = g
        SD = (S, D)
        G = sp.Poly(F.as_expr().subs({S: sg[0] * SD[perm[0]], D: sg[1] * SD[perm[1]]}, simultaneous=True), m, S, D)
        mono0, c0 = F.terms()[0]
        g0 = G.coeff_monomial(mono0)
        if g0 != 0 and (G * c0 - F * g0).is_zero:
            out.append(g)
    return out


def pair_key(r, stab):
    """Orbit of (curve, cell set) under the stabiliser of the curve."""
    A = [tuple(c) for c in r['cells']]
    return (r['curve'], min(tuple(sorted(act_cell(g, c) for c in A)) for g in stab))


BOARD = [[(1, 0), (-1, -1), (0, 1)], [(-1, 1), (0, 0), (1, -1)], [(0, -1), (1, 1), (-1, 0)]]


def cells_of(mask):
    """Cells of a board picture (X = square required)."""
    return [list(BOARD[r][c]) for r, row in enumerate(mask.split('/')) for c, ch in enumerate(row) if ch == 'X']


def load_records(path):
    """Flatten lifts.json (records grouped by curve) into a list of records with cells."""
    d = json.load(open(path))
    L = []
    for cid, rs in d['records'].items():
        for r in rs:
            r = dict(r, curve=cid, g_B=d['g_B'][cid], cells=cells_of(r['mask']))
            r['n_cells'] = len(r['cells'])
            r.setdefault('constants', [])
            r.setdefault('vanishing_cells', [])
            L.append(r)
    return L


def lab(r):
    return '%s %s' % (r.get('config'), r['mask'])


def main():
    L = load_records(os.path.join(HERE, 'lifts.json'))
    C = {c['id']: c for c in json.load(open(os.path.join(HERE, 'curves_data.json')))['curves']}
    degenerate = {cid for cid, c in C.items()
                  if c.get('degree') == 1 and line_vector(c['equation']) in DEGENERATE_LINES}
    by = collections.defaultdict(list)
    for r in L:
        by[r['curve']].append(r)
    stabs = {cid: stabiliser(c['equation']) for cid, c in C.items()}
    ok = [cid for cid, c in C.items() if c.get('status') == 'ok']
    print('curves (board orbits):', len(C), ' computed:', len(ok), ' records:', len(L))
    for cid, c in C.items():
        if c.get('status') != 'ok':
            print('  not computed:', cid, 'degree', c.get('degree'), '-', c.get('status', '')[:90])
    print('  degenerate curves (cell lines, equal-entries lines):', sorted(degenerate))

    print('\n== least lift genus on 9 / 8 / 7 / 6 cells (g_B; aliases) ==')
    for cid in ok:
        rs = by[cid]
        mins = [min(r['genus'] for r in rs if r['n_cells'] == n) for n in (9, 8, 7, 6)]
        print('  %-26s deg %-2s g_B %d  %-20s %s' % (cid, C[cid]['degree'], C[cid]['g_B'], mins,
                                                    ','.join(C[cid].get('aliases', []))[:80]))

    print('\n== quartics with exactly one non-square cell c0: lift to X_(9 - c0), and least over seven cells without c0 ==')
    print('  curve | g_B | c0 | k | k_div | b | genus | field | singular points (point, mult, branches, cells through) | least 7-cell genus')
    stat = collections.Counter()
    for cid in ok:
        c = C[cid]
        ns = [tuple(x) for x in c.get('nonsquare_cells', [])]
        if c['degree'] < 2 or len(ns) != 1:
            continue
        c0 = ns[0]
        r8 = [r for r in by[cid] if r['n_cells'] == 8 and c0 not in map(tuple, r['cells'])][0]
        r7 = min((r for r in by[cid] if r['n_cells'] == 7 and c0 not in map(tuple, r['cells'])),
                 key=lambda r: r['genus'])
        sing = [(o['point'] or ('%d pts' % o['n_points']), o['multiplicity'], o['branches_per_point'],
                 len(o['cells_through'])) for o in c['singular_orbits']]
        stat[(c['g_B'], r8['genus'], r7['genus'])] += 1
        print('  %s | %d | %s | %d | %d | %d | %d | %s | %s | %d' % (cid, c['g_B'], c0, r8['k'], r8['k_div'],
                                                                r8['b'], r8['genus'], r8['field'], sing, r7['genus']))
    print('  (g_B, genus on X_(9-c0), least seven-cell genus) -> count:', sorted(stat.items()))

    print('\n== lifts of genus <= 1 on seven or more cells (one per board orbit of (curve, cell set)) ==')
    seen, nhit = set(), collections.Counter()
    for r in L:
        if r['n_cells'] >= 7 and r['genus'] <= 1:
            key = pair_key(r, stabs[r['curve']])
            if key in seen:
                continue
            seen.add(key)
            kind = 'degenerate' if r['curve'] in degenerate else ('over Q' if r['field'] == 'Q' else 'field')
            nhit[(kind, r['n_cells'], 'line' if C[r['curve']]['degree'] == 1 else 'curve')] += 1
            print('  %-26s %s n=%d g_B=%d k=%d b=%d genus=%d comps=%d field=%s %s' % (
                r['curve'], lab(r), r['n_cells'], r['g_B'], r['k'], r['b'], r['genus'], r['components'],
                r['field'], '(degenerate)' if kind == 'degenerate' else ''))
    print('  counts:', dict(nhit))

    print('\n== near misses: genus 2..5 on seven cells, non-degenerate curves ==')
    seen, near = set(), collections.Counter()
    for r in sorted(L, key=lambda r: (r['genus'], r['curve'])):
        if r['n_cells'] == 7 and 2 <= r['genus'] <= 5 and r['curve'] not in degenerate:
            key = pair_key(r, stabs[r['curve']])
            if key in seen:
                continue
            seen.add(key)
            near[(r['genus'], r['field'] == 'Q', C[r['curve']]['degree'])] += 1
            print('  genus %d  %-26s %s g_B=%d k=%d b=%d field=%s' % (r['genus'], r['curve'], lab(r), r['g_B'],
                                                                     r['k'], r['b'], r['field']))
    print('  counts (genus, over Q, plane degree):', sorted(near.items()))

    print('\n== least genus of a lift defined over Q, non-degenerate curves ==')
    for n in (9, 8, 7, 6):
        best = sorted(((r['genus'], r['curve'], lab(r)) for r in L
                       if r['n_cells'] == n and r['field'] == 'Q' and r['curve'] not in degenerate))[:6]
        print('  %d cells:' % n, best)


if __name__ == '__main__':
    main()
