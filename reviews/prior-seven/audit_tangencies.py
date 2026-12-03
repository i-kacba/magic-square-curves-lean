#!/usr/bin/env python3
"""Reproduce the 18 tangent conics and the 28 conics through the seed."""

from collections import Counter
from itertools import combinations, product
from math import gcd, lcm, prod

from sympy import Matrix, Rational, factorint

from audit_pencil import CELLS, SEED, forms, root


LINE = {c: Matrix((1, *c)) for c in CELLS}
P = Matrix(SEED)


def primitive_matrix(N):
    denominator = lcm(*(int(Rational(v).q) for v in N))
    values = tuple(int(denominator*v) for v in N)
    g = gcd(*values)
    if next(x for x in values if x) < 0:
        g = -g
    return tuple(x//g for x in values)


def general_position(cells):
    return all(Matrix.hstack(*(LINE[c] for c in triple)).det()
               for triple in combinations(cells, 3))


def value(M, v):
    return (v.T*M*v)[0]


def tangent_set(N):
    return {c for c, line in LINE.items() if not value(N, line)}


def orbit_key(N):
    keys = []
    for exchange, s, d in product((False, True), (-1, 1), (-1, 1)):
        G = Matrix(((1, 0, 0), (0, 0, s), (0, d, 0))) if exchange else Matrix.diag(1, s, d)
        keys.append(primitive_matrix(G*N*G.T))
    return min(keys)


def square_class(v):
    n = int(abs(v.p*v.q))
    return (1 if v > 0 else -1)*prod(p for p, power in factorint(n).items() if power % 2)


def five_tangencies():
    matrices = {}
    count = 0
    for T in combinations(CELLS, 5):
        if not general_position(T):
            continue
        count += 1
        rows = [(1, i*i, j*j, 2*i, 2*j, 2*i*j) for i, j in T]
        (v,) = Matrix(rows).nullspace()
        a, b, c, d, e, f = v
        N = Matrix(((a, d, e), (d, b, f), (e, f, c)))
        assert N.det() != 0
        matrices[primitive_matrix(N)] = N
    multiplicities = Counter()
    for N in matrices.values():
        T = tangent_set(N)
        multiplicities[len(T)] += 1
        # A contact point makes exactly one of the tangent forms vanish.
        # The remaining tangent classes still disagree, for every contact.
        for c in T:
            point = N*LINE[c]
            remaining = [(LINE[d].T*point)[0] for d in T if d != c]
            assert all(remaining)
            assert len({square_class(Rational(v)) for v in remaining}) > 1
    assert count == 28 and len(matrices) == 18
    assert multiplicities == {5: 16, 6: 2}
    # Upper-triangular entries of the four published dual representatives.
    representatives = [((0, 1, -2, -2, -2, 4), 8),
                       ((2, 0, 0, -2, -1, -2), 2),
                       ((4, -1, 0, -2, 0, -4), 4),
                       ((6, -1, -1, -4, -1, -4), 4)]
    expected_orbits = {}
    for (a, d, e, b, f, c), size in representatives:
        representative = Matrix(((a, d, e), (d, b, f), (e, f, c)))
        expected_orbits[orbit_key(representative)] = size
    assert Counter(orbit_key(N) for N in matrices.values()) == expected_orbits
    print("Five tangencies: 28 five-sets, 18 conics, 4 orbits; obstructions survive every tangency")


def through_seed():
    count = 0
    accepted = []
    matrices = set()
    kept = {c for c, v in forms(SEED).items() if root(v) is not None}
    for T in combinations(CELLS, 4):
        if not general_position(T):
            continue
        count += 1
        c1, c2, c3, c4 = [LINE[c] for c in T]
        basis = Matrix.hstack(c1, c2, c3)
        weights = basis.inv()*c4
        G = basis*Matrix.diag(*weights)
        assert all(weights)
        p, q, r = G.T*P
        assert all((p, q, r, p+q+r, p+q, p+r, q+r))
        delta = -16*p*q*r*(p+q+r)
        disc_root = root(delta)
        if disc_root is None:
            continue
        accepted.append(T)
        A, B = -(p+q)**2, 2*(q*r-p*(p+q+r))
        for beta in {(-B+disc_root)/(2*A), (-B-disc_root)/(2*A)}:
            gamma = -1-beta
            simple = Matrix(((0, 1, beta), (1, 0, gamma), (beta, gamma, 0)))
            N = G.inv().T*simple*G.inv()
            key = primitive_matrix(N)
            assert key not in matrices
            matrices.add(key)
            assert N.det() != 0 and value(N.adjugate(), P) == 0
            assert tangent_set(N) == set(T) <= kept
            secants = sorted(kept-set(T))
            assert len(secants) == 3
            assert all(value(N.adjugate(), LINE[c].cross(LINE[d])) != 0
                       for c, d in combinations(secants, 2))
    assert (count, len(accepted), len(matrices)) == (78, 14, 28)
    print("Seed conics: 78 four-sets, 14 square discriminants, 28 distinct smooth conics")
    print("Every seed conic has four selected tangents and six separate secant contacts")


if __name__ == "__main__":
    five_tangencies()
    through_seed()
