"""Upper bounds for h1(y) / (3 c2(y) - c1^2(y)) at the non-cyclic quotient singularities that can be
obtained by contracting smooth rational curves on the minimal resolution of a seven- or eight-square
surface (PART3.md section 1.3).

On X~_A every smooth rational curve has C^2 = -2 (node curves, pairwise disjoint) or C^2 <= -4, so
no exceptional curve has square -3.  The star-shaped quotient graphs of types (2,3,3), (2,3,4) and
(2,3,5) all need an arm with n = 3, i.e. [3] or [2,2], and are excluded.  What remains is the
dihedral type <b; [2]; [2]; c>: centre b >= 4 (it meets two node curves), two arms [2], and a third
admissible arm c (entries 2 or >= 4, no two adjacent 2s).

Its index-2 cyclic cover is the cyclic quotient with string [reverse(c), 2b - 2, c]: the double cover
of the resolution branched along the two [2] arms turns them into (-1)-curves, doubles the centre to
square -2b and splits the third arm; contracting the two (-1)-curves gives the string.  Pulling back
along the resolution-level rational map gives W_G in W_H, and the involution swaps the torus weights
(e1, e2) -> (e2, e1), so its trace on the H-obstruction space is O(m^2).  Hence
    hbar0(G) >= hbar0(H) / 2,   h1(G) <= (c2 - c1^2)(G)/6 - hbar0(H)/2.

  python surfaces/invariants/star_bound.py
"""
import json
import os
from fractions import Fraction as Fr
from itertools import product

import local_invariants as L
from chain_scan import admissible, rq

HERE = os.path.dirname(os.path.abspath(__file__))


def solve(M, rhs):
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(y)] for row, y in zip(M, rhs)]
    for i in range(n):
        p = next(j for j in range(i, n) if A[j][i] != 0)
        A[i], A[p] = A[p], A[i]
        for j in range(n):
            if j != i and A[j][i] != 0:
                f = A[j][i] / A[i][i]
                A[j] = [a - f * b for a, b in zip(A[j], A[i])]
    return [A[i][n] / A[i][i] for i in range(n)]


def star_chern(b, c, order):
    """c2(y) - c1^2(y) and 3 c2(y) - c1^2(y) for the star <b; [2]; [2]; c> with group order |G|."""
    # vertices: 0 centre, 1 and 2 the [2] arms, 3.. the third arm in order away from the centre
    selfint = [b, 2, 2] + list(c)
    n = len(selfint)
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = -selfint[i]
    edges = [(0, 1), (0, 2), (0, 3)] + [(3 + i, 4 + i) for i in range(len(c) - 1)]
    for i, j in edges:
        M[i][j] = M[j][i] = 1
    a = solve(M, [s - 2 for s in selfint])           # (sum a_i E_i).E_j = K.E_j = b_j - 2
    c1sq = sum(a[i] * a[j] * M[i][j] for i in range(n) for j in range(n))
    c2 = (n + 1) - Fr(1, order)
    return c2 - c1sq, 3 * c2 - c1sq


def main():
    rows = []
    seen = set()
    for b in (4, 5, 6, 8):
        for length in (1, 2, 3):
            for c in product((2, 4, 5, 6), repeat=length):
                if not admissible(c) or (b, c) in seen:
                    continue
                seen.add((b, c))
                cover = list(reversed(c)) + [2 * b - 2] + list(c)
                r, q = rq(cover)
                hb_cover = L.cubic_coefficient(r, q)
                w, bmy = star_chern(b, c, 2 * r)
                h1_max = w / 6 - hb_cover / 2
                rows.append({"centre": b, "third_arm": list(c), "cover_string": cover, "cover_rq": [r, q],
                             "group_order": 2 * r, "hbar0_cover": str(hb_cover), "c2_minus_c1sq": str(w),
                             "3c2_minus_c1sq": str(bmy), "h1_upper": str(h1_max),
                             "ratio_upper": float(h1_max / bmy)})
    rows.sort(key=lambda x: -x["ratio_upper"])
    json.dump({"count": len(rows), "max_ratio_upper": rows[0]["ratio_upper"], "rows": rows},
              open(os.path.join(HERE, "star_bound.json"), "w"), indent=1)
    print("stars:", len(rows), "  8/243 =", float(Fr(8, 243)))
    for x in rows[:8]:
        print("%.5f  <%d; [2]; [2]; %s>  cover %s  h1 <= %s" % (
            x["ratio_upper"], x["centre"], x["third_arm"], x["cover_string"], x["h1_upper"]))


if __name__ == "__main__":
    main()
