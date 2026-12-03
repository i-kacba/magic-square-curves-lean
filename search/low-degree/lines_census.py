"""Line census (REPORT.md, Theorem L).

Every line L of P^2 that carries a lift of genus <= 1 to X_A with |A| = 7 or 8 passes
through two crossing points of the arrangement at which >= 2 lines of A meet
(Lemma L1).  We enumerate all lines through two of the 20 crossing points, run the
genus criterion for every cell set of size 6..9, and keep the (line, A) pairs of
genus <= 1, one per orbit of the board symmetry group.

Run:  .venv/bin/python search/low-degree/lines_census.py  (about a minute)
Writes search/low-degree/census_lines.json.
"""
import itertools
import json
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(__file__))
from lowdeg import (CELLS, SYMS, act_set, mask, complement, analyze, crossing_points, cross,
                    normalize_proj, dot, t, u, cell_form)
from curves_common import act_line, degeneracy_of_curve, follow_up, public

HERE = os.path.dirname(os.path.abspath(__file__))


def lines_through_crossings():
    cp = crossing_points()
    lines = {}
    for p, q in itertools.combinations(sorted(cp), 2):
        L = normalize_proj(cross(p, q))
        lines.setdefault(L, set()).update([p, q])
    return cp, {L: sorted(pts) for L, pts in lines.items()}


def line_key(g, L, A):
    return (normalize_proj(act_line(g, L)), act_set(g, A))


def main():
    cp, lines = lines_through_crossings()
    cell_lines = {normalize_proj(cell_form(c)): c for c in CELLS}
    records = []
    seen = set()
    stats = {k: {'pairs': 0, 'genus<=1_orbits': 0} for k in (6, 7, 8, 9)}
    for L, pts in sorted(lines.items()):
        p, q = pts[0], pts[1]
        param = tuple(sp.expand(p[k] * t + q[k] * u) for k in range(3))
        degen = degeneracy_of_curve(param)
        mult = {P: [c for c in cp[P]] for P in pts}
        for k in (6, 7, 8, 9):
            for A in itertools.combinations(CELLS, k):
                stats[k]['pairs'] += 1
                key = min(line_key(g, L, A) for g in SYMS)
                if key in seen:
                    continue
                res = analyze(param, A)
                if 'in_cell_line' in res:
                    continue  # L is a cell line of A: handled separately (degenerate)
                if res['genus'] > 1:
                    continue
                seen.add(key)
                orbit = {line_key(g, L, A) for g in SYMS}
                stats[k]['genus<=1_orbits'] += 1
                pattern = sorted([len([c for c in cp[P] if c in A]) for P in pts
                                  if len([c for c in cp[P] if c in A]) >= 2], reverse=True)
                rec = {
                    'curve': {'type': 'line', 'equation': list(L),
                              'equation_text': '%d*m + %d*S + %d*D = 0' % L,
                              'param': [str(x) for x in param],
                              'crossing_points': [list(P) for P in pts],
                              'cell_line': list(cell_lines[L]) if L in cell_lines else None},
                    'k': k,
                    'orbit_key': [list(key[0]), [list(c) for c in key[1]]],
                    'orbit_size': len(orbit),
                    'complement': [list(c) for c in complement(A)],
                    'A_multiplicities_at_crossings': pattern,
                    'degenerate': degen,
                }
                rec.update(public(res))
                if not degen or True:
                    fu = follow_up(param, A, res)
                    rec.update(fu)
                records.append(rec)
    out = {'description': 'Lines through >= 2 crossing points with a lift of genus <= 1 to X_A, '
                          'one record per orbit of (line, A) under the 8 board symmetries.',
           'n_lines': len(lines), 'stats': stats, 'records': records}
    with open(os.path.join(HERE, 'census_lines.json'), 'w') as f:
        json.dump(out, f, indent=1, default=str)
    print('lines through >= 2 crossings:', len(lines))
    for k in (6, 7, 8, 9):
        rs = [r for r in records if r['k'] == k]
        print('k=%d: %d orbits of genus<=1 lifts; nondegenerate lines: %d; over Q: %d; '
              'nondeg & over Q: %d' % (
                  k, len(rs), sum(1 for r in rs if not r['degenerate']),
                  sum(1 for r in rs if r['components_over_Q']),
                  sum(1 for r in rs if r['components_over_Q'] and not r['degenerate'])))
        for r in rs:
            if not r['degenerate']:
                print('   ', r['curve']['equation_text'], r['mask'], 'pat', r['A_multiplicities_at_crossings'],
                      'r', r['r'], 'B', r['B'], 'g', r['genus'], 'field', r['field_generators'],
                      r.get('tower', ''), r.get('genus_one', {}).get('rank_bounds', ''),
                      'cand' if r.get('new_example_candidate') else '')


if __name__ == '__main__':
    main()
