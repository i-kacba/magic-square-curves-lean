#!/usr/bin/env python3
"""Independent exact checks for the line pencil, value pencils and A9."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, lcm


CELLS = tuple(product((-1, 0, 1), repeat=2))
CENTRE = (0, 0)
SEED = (180625, -41496, 138600)


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def primitive(v):
    g = gcd(*v)
    if next(u for u in v if u) < 0:
        g = -g
    return tuple(u//g for u in v)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def root(value):
    q = Q(value)
    if q < 0:
        return None
    n, d = isqrt(q.numerator), isqrt(q.denominator)
    return Q(n, d) if (n*n, d*d) == (q.numerator, q.denominator) else None


def forms(point):
    return {c: dot((1, *c), point) for c in CELLS}


def add(P, Qp, a):
    # Short Weierstrass form y^2 = x^3 + a*x + b.
    if P is None or Qp is None:
        return Qp if P is None else P
    x, y = P
    v, w = Qp
    if x == v and y+w == 0:
        return None
    slope = (3*x*x+a)/(2*y) if x == v else (w-y)/(v-x)
    nx = slope*slope-x-v
    return nx, slope*(x-nx)-y


def multiply(n, P, a):
    H = None
    for bit in bin(n)[2:]:
        H = add(H, H, a)
        if bit == "1":
            H = add(H, P, a)
    return H


def orbit(point):
    return tuple(sorted(abs(x/point[0]) for x in point[1:]))


def branch_groups(L, cells):
    groups = {}
    for cell in cells:
        p = primitive(cross(L, (1, *cell)))
        groups.setdefault(p, []).append(cell)
    return groups


def audit_seed_line_pencil():
    crossings = {
        primitive(cross((1, *i), (1, *j))) for i, j in combinations(CELLS, 2)
    }
    special = {primitive(cross(p, q)) for p, q in combinations(sorted(crossings), 2)}
    assert len(crossings) == 20 and len(special) == 69
    assert all(dot(L, SEED) for L in special)
    largest_m_coefficient = max(abs(L[0]) for L in special)
    assert largest_m_coefficient < 8

    seed_values = forms(SEED)
    kept = tuple(c for c, value in seed_values.items() if root(value) is not None)
    noncentral = tuple(c for c in kept if c != CENTRE)
    assert len(kept) == 7
    pencil = {primitive(cross(SEED, p)) for p in crossings}
    sizes = Counter()
    low_directions = set()
    recipes = Counter()
    outcomes = Counter()
    orbits = set()
    for L in sorted(pencil):
        rank = len(branch_groups(L, kept))-1
        if rank < 6:
            sizes[rank] += 1
        # A primitive affine direction parallel to L.
        ds, dd = primitive((L[2], -L[1]))
        if rank == 4:
            low_directions.add((ds, dd))
        for selected in combinations(noncentral, 5):
            groups = branch_groups(L, (CENTRE, *selected))
            if len(groups) != 4:
                continue
            recipes[ds, dd] += 1
            if dd == 0:
                continue
            branches = [min(group) for group in groups.values() if CENTRE not in group]
            slopes = [i*ds+j*dd for i, j in branches]
            K = slopes[0]*slopes[1]*slopes[2]
            offsets = [Q(K, k)*seed_values[c] for c, k in zip(branches, slopes)]
            a = sum(offsets)
            b = sum(u*v for u, v in combinations(offsets, 2))
            short_a = 81*b-27*a*a
            P = (3*a, 27*K*root(seed_values[branches[0]])*root(seed_values[branches[1]])
                 *root(seed_values[branches[2]]))
            # Mazur's list for a curve with full rational 2-torsion.
            assert all(multiply(n, P, short_a) is not None for n in (2, 4, 6, 8))
            for n in range(3, 12, 2):
                X, _ = multiply(n, P, short_a)
                t = (X-3*a)/(9*K)
                m, s, d = SEED
                point = (Q(m), s+t*ds, d+t*dd)
                values = forms(point)
                if min(values.values()) <= 0:
                    outcomes["nonpositive"] += 1
                    continue
                assert len(set(values.values())) == 9
                assert all(root(values[c]) is not None for c in selected)
                assert sum(root(v) is not None for v in values.values()) == 6
                key = orbit(point)
                assert key != orbit(tuple(map(Q, SEED))) and key not in orbits
                orbits.add(key)
                outcomes["six_distinct"] += 1
    assert sizes == {4: 4, 5: 9}
    assert low_directions == {(1, 0), (1, -1), (41496, 42025), (139129, 138600)}
    assert sum(recipes.values()) == 14 and recipes[1, 0] == 4
    assert outcomes == {"nonpositive": 4, "six_distinct": 46}
    print("69 arrangement joins miss the seed; largest centre coefficient", largest_m_coefficient)
    print("Line pencil", sorted(sizes.items()), sorted(recipes.items()), dict(outcomes), flush=True)


def histogram(second, prime):
    # Linear forms v*P_i + u*(Q_i-P_i). A denominator clearing is shared.
    P, R = forms(SEED), forms(second)
    den = lcm(*(Q(x).denominator for x in R.values()))
    integral = [(int(den*P[c]), int(den*(R[c]-P[c]))) for c in CELLS]
    hist = Counter()
    for u, v in [(t, 1) for t in range(prime)]+[(1, 0)]:
        residues = Counter(
            0 if (z:=(a*v+b*u) % prime)==0 else pow(z, (prime-1)//2, prime)
            for a, b in integral
        )
        hist[residues[0]+max(residues[1], residues[prime-1])] += 1
    return hist


def audit_values():
    m, s, d = SEED
    turn, flip = (m, -d, s), (m, -d, -s)
    scale = Q(17, 13)**2
    mixed = tuple(scale*v for v in (105625, -23256, 50400))
    assert histogram(turn, 23) == {5: 11, 6: 8, 7: 3, 8: 2}
    assert histogram(mixed, 29) == {5: 14, 6: 11, 7: 5}
    pivot = (-1, 1)
    assert forms(SEED)[pivot] == forms(flip)[pivot] == 360721
    assert root(360721) is None
    print("Value pencils modulo 23 and 29 agree; Flip has fixed nonsquare 360721", flush=True)

    c, x, y = 210, 490, 9800
    assert y*y == x*(x*x-c*c)
    assert add((Q(x), Q(y)), (Q(x), Q(y)), -c*c)[0] == Q(841, 4)
    print("E_210 point (490, 9800) has doubled abscissa 841/4", flush=True)


if __name__ == "__main__":
    audit_seed_line_pencil()
    audit_values()
