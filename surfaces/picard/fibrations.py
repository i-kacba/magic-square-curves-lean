"""Genus-5 fibrations of the seven- and eight-square surfaces from quadrics of rank 3 and 4.

X_A is cut out by the diagonal quadrics sum_c lam_c x_c^2 with sum_c lam_c l_c = 0.  Such a
quadric has rank |supp lam|; rank 3 occurs exactly for the collinear triples (triple points)
of A, with lam = (1, -2, 1) (the three cells are an arithmetic progression), and rank 4 for
the 4-subsets of A containing no collinear triple (four forms in three variables have a
unique relation, with all coefficients non-zero).  REPORT.md, Proposition F1:
  * rank 3, triple point p = {P, M, Q}: x_P^2 + x_Q^2 = 2 x_M^2 is a cone with vertex P^{k-4}
    over a conic; X_A -> conic = P^1 is the Stein factorisation of the pencil of lines through
    p; the fibre is one component of the preimage of a line through p, of genus 1 + 2^{k-5}(k-6)
    (5, 17, 49 for k = 7, 8, 9); the rank-4 fibres have the same genus
    and the rank-3 fibrations are defined over Q (the conic has the rational point (1:1:1)).
  * rank 4, 4-set Q: the quadric is a cone with vertex P^{k-5} over a smooth quadric surface
    in P^3; its two rulings give two fibrations whose fibres lie over the conics tangent to
    the four lines of Q; the rulings are defined over Q(sqrt(disc)), disc = prod lam_c, and
    are conjugate when disc is not a square.
Output: fibrations.json, a table per configuration.
"""
import json
import os
from fractions import Fraction
from itertools import combinations
from math import isqrt

from grid import CELLS, HERE, TRIPLES, cellname, load_configurations


def relation(cells):
    """Integer relation sum lam_c l_c = 0 for four cells (unique up to scale)."""
    import sympy
    M = sympy.Matrix([[1, CELLS[c][0], CELLS[c][1]] for c in cells]).T
    ns = M.nullspace()
    assert len(ns) == 1
    v = ns[0]
    den = sympy.ilcm(*[x.q for x in v])
    v = [int(x * den) for x in v]
    from math import gcd
    g = 0
    for x in v:
        g = gcd(g, x)
    return [x // g for x in v]


def squarefree(n):
    sign = -1 if n < 0 else 1
    n = abs(n)
    out = 1
    d = 2
    while d * d <= n:
        while n % (d * d) == 0:
            n //= d * d
        if n % d == 0:
            out *= d
            n //= d
        d += 1
    return sign * out * n


def main():
    conf = load_configurations()
    result = {}
    for name in sorted(conf):
        A = conf[name]
        if len(A) < 7:
            continue
        k = len(A)
        trip = [t for t in TRIPLES if t <= A]
        rank3 = [sorted(cellname(c) for c in t) for t in trip]
        rank4 = []
        for Q in combinations(sorted(A), 4):
            if any(t <= set(Q) for t in trip):
                continue
            lam = relation(Q)
            assert all(lam)
            disc = 1
            for x in lam:
                disc *= x
            field = squarefree(disc)
            rank4.append({'cells': [cellname(c) for c in Q], 'relation': lam,
                          'rulings_field': 'Q' if field == 1 else f'Q(sqrt({field}))'})
        nQ = sum(1 for r in rank4 if r['rulings_field'] == 'Q')
        genus3 = 1 + 2 ** (k - 5) * (k - 6)
        result[name] = {'k': k, 'rank3': rank3, 'rank4': rank4,
                        'n_fibrations': len(rank3) + 2 * len(rank4),
                        'n_fibrations_over_Q': len(rank3) + 2 * nQ,
                        'fibre_genus_rank3': genus3}
        print(f"{name}: {len(rank3)} rank-3 + 2 x {len(rank4)} rank-4 = {len(rank3) + 2 * len(rank4)} "
              f"fibrations; over Q: {len(rank3) + 2 * nQ}; ruling fields: "
              + ', '.join(sorted({r['rulings_field'] for r in rank4})))
    with open(os.path.join(HERE, 'fibrations.json'), 'w') as fh:
        json.dump(result, fh, indent=1)


if __name__ == '__main__':
    main()
