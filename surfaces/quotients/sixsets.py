"""The sixteen six-square configurations: combinatorics relevant to the K3
quotients, and which seven-square configurations contain them.

For a six-cell set B:
  * collinear triples inside B (triple points of the six lines);
  * pairs of parallel triples inside B (two parallel grid lines): then the
    double plane y^2 = prod_B l_c is birationally Km(E x E), E: y^2 = x^3 - x
    (REPORT.md, Proposition 5);
  * whether the six dual grid points lie on a smooth conic (then the six lines
    are tangent to the dual conic and the double plane is the Kummer surface of
    a genus-2 Jacobian, REPORT.md, Proposition 4);
  * Bremner's label and the geometric Picard number of the octic K3 X_B from
    Auel-Singer, arXiv:2609.09351, Table 2 (cited, not recomputed).

Run:  python sixsets.py > sixsets.txt
"""
from fractions import Fraction
from itertools import combinations

from arrangement import (CELLS, D4, FULL, TRIPLE, act, bits, board_picture, canon_set,
                         cellname, orbit_reps, popcount, setname)
from catalogue import bremner_label

# Auel-Singer Table 2 (orbits numbered as Bremner's I..XVI): geometric Picard rank
RHO_AUEL_SINGER = {1: 19, 2: 20, 3: 20, 4: 20, 5: 20, 6: 20, 7: 19, 8: 18, 9: 18, 10: 19,
                   11: 19, 12: 19, 13: 20, 14: 19, 15: 18, 16: 19}
ROMAN = ['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII', 'IX', 'X', 'XI', 'XII', 'XIII',
         'XIV', 'XV', 'XVI']


def rank_q(rows):
    M = [[Fraction(x) for x in r] for r in rows]
    rk, col = 0, 0
    ncol = len(M[0])
    for col in range(ncol):
        piv = None
        for r in range(rk, len(M)):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(len(M)):
            if r != rk and M[r][col] != 0:
                f = M[r][col] / M[rk][col]
                M[r] = [a - f * b for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk


def on_conic(cells):
    """Do the dual points (1, i, j) lie on a conic (possibly degenerate)?"""
    rows = []
    for c in cells:
        i, j = CELLS[c]
        w = 1
        rows.append([w * w, i * i, j * j, w * i, w * j, i * j])
    return rank_q(rows) <= 5


def parallel_pairs(B):
    tr = [m for m in TRIPLE.values() if m & B == m]
    return [(a, b) for a, b in combinations(tr, 2) if a & b == 0]


if __name__ == '__main__':
    reps = orbit_reps(6)
    sevens = sorted({canon_set(sum(1 << c for c in comb)) for comb in combinations(range(9), 7)})
    rows = []
    for key in sorted(reps, key=lambda k: ROMAN.index(bremner_label(k))):
        B = key
        lab = bremner_label(B)
        tr = [m for m in TRIPLE.values() if m & B == m]
        conic = on_conic(bits(B))
        pp = parallel_pairs(B)
        smooth_conic = conic and not pp and len(tr) == 0
        rows.append((lab, B, len(tr), len(pp), conic, smooth_conic,
                     RHO_AUEL_SINGER[ROMAN.index(lab) + 1]))
        print(f"{lab:5s} B={setname(B)} board {board_picture(B)} triples={len(tr)} "
              f"parallel pairs={len(pp)} on a conic={conic} (smooth: {smooth_conic}) "
              f"rho(X_B)={RHO_AUEL_SINGER[ROMAN.index(lab) + 1]}")
    # the seven-square configurations, numbered as in catalogue.py, and their six-subsets
    print()
    reps7 = {}
    for comb in combinations(range(9), 7):
        A = sum(1 << c for c in comb)
        reps7.setdefault(canon_set(A), A)
    reps7 = sorted(reps7.values(), key=canon_set)
    for k, A in enumerate(reps7):
        labs = [(cellname(c), bremner_label(A & ~(1 << c))) for c in bits(A)]
        print(f"A{k + 1} (released {setname(FULL ^ A)}): X_A covers X_B for B = A minus "
              + ', '.join(f"{c}: {l}" for c, l in labs))
    # Bremner's configuration
    from arrangement import IDX
    ABr = FULL ^ ((1 << IDX[(-1, 0)]) | (1 << IDX[(-1, 1)]))
    k = [canon_set(A) for A in reps7].index(canon_set(ABr))
    print(f"Bremner's square: released {setname(FULL ^ ABr)}, configuration A{k + 1}; "
          + ', '.join(f"{cellname(c)}: {bremner_label(ABr & ~(1 << c))}" for c in bits(ABr)))
    # all six-sets of dual grid points on a smooth conic
    print()
    n_conic = 0
    for comb in combinations(range(9), 6):
        B = sum(1 << c for c in comb)
        if on_conic(comb) and not any(m & B == m for m in TRIPLE.values()):
            n_conic += 1
            print('six points on a smooth conic:', setname(B), bremner_label(B))
    print('number of six-sets on a smooth conic:', n_conic)
