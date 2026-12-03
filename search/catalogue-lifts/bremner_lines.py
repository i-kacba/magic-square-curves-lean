"""Lines through Bremner's point B = (180625 : -41496 : 138600) and a special point of the extended
arrangement (pairwise intersections of the nine cell lines and the four lines S = 0, D = 0,
S = +-D): the lift to Bremner's seven-cell set A_B (configuration 7b), its genus, quotients and,
for genus 2..10, its rational points.  The lift through B is defined over Q (B is a rational
point with all cells non-zero, so it lies on a Galois-stable component).
Run: .venv/bin/python -B search/catalogue-lifts/bremner_lines.py [H]   (search height, default 40)
"""
import itertools
import json
import math
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ratcurves as rc  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
B = (180625, -41496, 138600)
VALS = {c: B[0] + c[0] * B[1] + c[1] * B[2] for c in rc.CELLS}
A_B = [c for c in rc.CELLS if VALS[c] > 0 and math.isqrt(VALS[c]) ** 2 == VALS[c]]
assert len(A_B) == 7


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(v):
    g = math.gcd(math.gcd(abs(v[0]), abs(v[1])), abs(v[2]))
    v = tuple(x // g for x in v)
    for x in v:
        if x:
            return v if x > 0 else tuple(-y for y in v)
    return v


def special_points():
    lines = [(1, c[0], c[1]) for c in rc.CELLS] + [(0, 1, 0), (0, 0, 1), (0, 1, -1), (0, 1, 1)]
    pts = set()
    for a, b in itertools.combinations(lines, 2):
        p = cross(a, b)
        if p != (0, 0, 0):
            pts.add(norm(p))
    return sorted(pts)


def main():
    H = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    out = []
    pts = special_points()
    print('A_B =', A_B, rc.mask(A_B), ';', len(pts), 'special points', flush=True)
    seen = set()
    for P in pts:
        line = norm(cross(B, P))
        if line in seen:
            continue
        seen.add(line)
        param = tuple(B[i] * rc.t + P[i] * rc.u for i in range(3))
        info = rc.lift(param, A_B, quotients=False)
        if 'degenerate' not in info and 2 <= info['genus'] <= 10:
            info = rc.lift(param, A_B)
        if 'degenerate' in info:
            continue
        through = [q for q in pts if sum(line[i] * q[i] for i in range(3)) == 0]
        rec = {'line': line, 'through_special_points': through, 'genus': info['genus'], 'k': info['k'],
               'b': info['b'], 'field_trivial': info['field_trivial'],
               'quotient_genera': sorted(q['genus'] for q in info['quotients'])}
        if 2 <= info['genus'] <= 10:
            g1 = [rc.genus_one_quotient(q) for q in info['quotients'] if q['genus'] == 1]
            rec['genus_one_quotients'] = g1
            complete = [q for q in g1 if q.get('complete')]
            if complete:
                tvals = complete[0]['t_values']
                rec['proof'] = 'rank-0 genus-one quotient %s (torsion %d)' % (complete[0]['equation'],
                                                                           complete[0]['torsion_order'])
                rec['t_candidates'] = tvals
                rec['boards'] = [rc.check_board(param, tu, A_B) for tu in tvals]
            rec['search_height'] = H
            rec['search_points'] = rc.search_lift(info, H)
            rec['search_boards'] = [rc.check_board(param, tu, A_B) for tu in rec['search_points']]
        print(line, 'through', len(through), 'pts: genus', info['genus'], 'k', info['k'], 'b', info['b'],
              'Q' if info['field_trivial'] else 'field', rec.get('proof', ''), rec.get('search_points', ''), flush=True)
        out.append(rec)
    json.dump({'B': B, 'A_B': A_B, 'lines': out}, open(os.path.join(HERE, 'bremner_lines.json'), 'w'),
              indent=1, default=str)


if __name__ == '__main__':
    main()
