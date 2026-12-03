"""Curves of X_A over the cell lines of A (inside the branch locus; PART2.md, section 4).

For c in A the preimage of the line l_c = 0 lies in {x_c = 0}; over it the other cells of A give a
(Z/2)^(k-2)-cover of the line, branched at the B' distinct points where the other cell lines of
A meet l_c; components have genus 1 + 2^(B'-3)(B'-4) (Lemma L1 applied to A minus c).  All points
of these curves are boards with a zero entry.

Run: .venv/bin/python -I search/low-degree/cell_line_lifts.py   (seconds)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lines_crosscheck import analyze_line, class_group_span  # noqa: E402
from patterns import configurations, prim, cross  # noqa: E402


def main():
    rows = []
    for name, A, _ in configurations():
        for c in A:
            L = (1, c[0], c[1])
            P = prim(cross(L, (0, 0, 1)) if any(cross(L, (0, 0, 1))) else cross(L, (0, 1, 0)))
            Q = prim(cross(L, (0, 1, 0)) if prim(cross(L, (0, 1, 0))) != P else cross(L, (1, 0, 0)))
            rest = [x for x in A if x != c]
            res = analyze_line(P, Q, rest)
            rows.append({'config': name, 'cell': list(c), 'B': res['B'], 'genus': res['genus'],
                         'classes': res['classes']})
    low = [r for r in rows if r['genus'] <= 1]
    for r in low:
        print(r)
    print('cell-line lifts of genus <= 1:', len(low), 'of', len(rows))
    with open(os.path.join(HERE, 'cell_line_lifts.json'), 'w') as fh:
        json.dump(rows, fh, indent=1)


if __name__ == '__main__':
    main()
