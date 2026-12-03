"""Square-root classes of genus-one curves with B = 0 and plane degree 2 mod 4 (PART2.md, section 3).

Let C be a plane curve whose normalisation E has genus one and whose lift to X_A is unramified over E
(B = 0). Each cell c of A then has a square root s_c of phi* l_c, a section of a line bundle L_c with
L_c^2 = M = phi* O(1); the class of L_c is one of the four square roots of M, an affine plane over F_2.
Lemma Theta (REPORT.md section 6): if deg M = 2 mod 4 and C misses the triple point of a complete grid
line {a, b, c} of A, then L_a, L_b, L_c are pairwise distinct.

This script decides, for each seven-cell configuration A and each set S of kept triple points that C
misses, whether there is a colouring eta: A -> F_2^2 that is injective on every complete grid line of
S. It records the minimal sets of kept triple points that C must pass through.

Run from the repository root: .venv/bin/python exotic/second/scripts/theta_colouring.py   (< 1 s)
Output: exotic/second/data/theta_colouring.json
"""
import json
import os
from itertools import combinations, product

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def det3(a, b, c):
    m = [(1,) + CELLS[a], (1,) + CELLS[b], (1,) + CELLS[c]]
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


LINES = [t for t in combinations(range(9), 3) if det3(*t) == 0]
assert len(LINES) == 8
cfg = json.load(open(os.path.join(ROOT, 'surfaces', 'invariants', 'configurations.json')))['configurations']
IDX = {c: k for k, c in enumerate(CELLS)}
out = {}
for c in cfg:
    if c['k'] != 7:
        continue
    A = sorted(IDX[tuple(x)] for x in c['cells'])
    kept = [t for t in LINES if set(t) <= set(A)]
    pos = {a: k for k, a in enumerate(A)}

    def colourable(S):
        for eta in product(range(4), repeat=len(A)):
            if all(len({eta[pos[a]] for a in t}) == 3 for t in S):
                return True
        return False

    status = {}
    for k in range(len(kept) + 1):
        for S in combinations(kept, k):
            status[S] = colourable(S)
    # minimal sets of kept triple points that a B = 0, d = 2 mod 4 curve must pass through:
    # complements of the maximal colourable S
    bad = [S for S, ok in status.items() if not ok]
    minimal_bad = [S for S in bad if not any(set(T) < set(S) for T in bad)]
    out[c['name']] = {
        'kept_triple_points': len(kept),
        'all_kept_lines_colourable': status[tuple(kept)],
        'minimal_non_colourable_sets_of_avoided_lines': [[[CELLS[a] for a in t] for t in S]
                                                         for S in minimal_bad]}
    print(c['name'], 'kept lines', len(kept), '| avoid all kept triple points possible:',
          status[tuple(kept)], '| minimal non-colourable avoided sets:', len(minimal_bad),
          'of sizes', sorted(len(S) for S in minimal_bad))
json.dump(out, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'theta_colouring.json'), 'w'), indent=1)
