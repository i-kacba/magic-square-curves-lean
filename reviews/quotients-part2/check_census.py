"""Recompute the bidouble-cover census on its rational (1,1) graphs."""

import argparse
from collections import Counter
from itertools import product
from math import gcd
from time import monotonic

from flint import fmpz_poly


def graph_data(matrix):
    a = fmpz_poly([0, 1])
    k, l, m, n = matrix
    u, v = k*a+l, m*a+n
    x, y = a*a-2*a-1, a*a+1
    z, w = u*u-2*u*v+2*v*v, u*u-2*v*v
    p, pe, q, qe = x*x, y*y, z*z, w*w
    # Actual homogeneous seven cell forms on the graph.
    centre = p*(q-qe)+pe*qe
    step_s = (pe-p)*(2*q-qe)
    step_d = (qe-q)*(2*pe-p)
    f1 = centre
    f2 = centre+step_d
    return centre, step_s, step_d, f1, f2


def branch_count(f, g):
    # Distinct geometric finite places in the union of the two odd divisors.
    def odd(poly):
        assert poly
        out = fmpz_poly([1])
        for fac, e in poly.factor_squarefree()[1]:
            if e % 2:
                out *= fac
        return out

    f_odd, g_odd = odd(f), odd(g)
    finite = f_odd.degree()+g_odd.degree()-f_odd.gcd(g_odd).degree()
    return finite+int(f.degree() % 2 or g.degree() % 2)


def census(bound):
    start = monotonic()
    cases = Counter()
    hits = []
    for matrix in product(range(-bound, bound+1), repeat=4):
        k, l, m, n = matrix
        if k*n == l*m or gcd(*matrix) != 1 or next(x for x in matrix if x) < 0:
            continue
        _, step_s, step_d, f, g = graph_data(matrix)
        b = branch_count(f, g)
        cases[b] += 1
        if b <= 4:
            assert step_s+step_d == 0
            hits.append(matrix)
    print(bound, dict(sorted(cases.items())), hits, "seconds", round(monotonic()-start, 2))
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bound", type=int, nargs="?", default=2)
    args = parser.parse_args()
    assert branch_count(*graph_data((1,1,1,0))[-2:]) == 4
    assert branch_count(*graph_data((1,0,0,1))[-2:]) == 16
    cases = census(args.bound)
    if args.bound == 12:
        assert cases == {4:4, 8:120, 12:180, 16:175424}


if __name__ == "__main__":
    main()
