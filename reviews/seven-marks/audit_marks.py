"""Exact local, birational, and reduction checks for seven-square marks."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, lcm


CELLS = tuple(product((-1, 0, 1), repeat=2))
M, S, D = 180625, -41496, 138600
N = 154
HALVES = ((-98, 1176), (350, 5880))


def add(P, R, n=N):
    if P is None or R is None:
        return R if P is None else P
    x, y = P
    z, w = R
    if x == z and y == -w:
        return None
    slope = Q(3 * x * x - n * n, 2 * y) if x == z else Q(w - y, z - x)
    a = slope * slope - x - z
    return a, slope * (x - a) - y


def mod_add(P, R, p):
    if P is None or R is None:
        return R if P is None else P
    x, y = P
    z, w = R
    if x == z and (y + w) % p == 0:
        return None
    numerator, denominator = (3 * x * x - N * N, 2 * y) if x == z else (w - y, z - x)
    slope = numerator * pow(denominator, -1, p) % p
    a = (slope * slope - x - z) % p
    return a, (slope * (x - a) - y) % p


def multiples(P, p):
    points = [None]
    while (R := mod_add(points[-1], P, p)) is not None:
        points.append(R)
    return points


def certificate():
    p = 37
    gens = [tuple(x % p for x in P) for P in HALVES]
    subgroup = {mod_add(P, R, p) for P, R in product(*(multiples(G, p) for G in gens))}
    exponent = lcm(*(len(multiples(P, p)) for P in subgroup))
    assert (len(subgroup), exponent) == (18, 6)
    all_points = {None} | {(x, y) for x, y in product(range(p), repeat=2)
                           if (y*y - x*x*x + N*N*x) % p == 0}
    torsion = {None, (0, 0), (N % p, 0), (-N % p, 0)}
    assert {mod_add(P, T, p) for P, T in product(subgroup, torsion)} == all_points
    print("full group order", len(all_points), "generated subgroup", len(subgroup), "exponent", exponent)
    t1, t2 = (mod_add(G, G, p) for G in gens)
    squares = {i * i % p for i in range(p)}
    witness_points = ((2, 11), (2, 26))
    assert set(witness_points) <= subgroup
    survivor = []
    for a, b in product(range(exponent), repeat=2):
        for R in sorted(subgroup - {None}):
            multiples_R = multiples(R, p)
            A = mod_add(t1, multiples_R[4*a % len(multiples_R)], p)
            B = mod_add(t2, multiples_R[4*b % len(multiples_R)], p)
            if A is not None and B is not None and (z := (2*A[0] - B[0] - N) % p) not in squares:
                print((a, b), "fails at R =", R, "with seventh cell", z)
                break
        else:
            survivor.append((a, b))
    assert survivor == [(0, 0), (0, 3), (3, 0), (3, 3)]
    assert all(gcd(a, b, exponent) > 1 for a, b in survivor)
    print("passing residues", survivor)
    for a, b in product(range(3), repeat=2):
        values = []
        for R in witness_points:
            mult = multiples(R, p)
            A = mod_add(t1, mult[4*a % len(mult)], p)
            B = mod_add(t2, mult[4*b % len(mult)], p)
            values.append(None if A is None or B is None else (2*A[0] - B[0] - N) % p)
        print("modulo 3", (a, b), "seventh cells at the two witnesses", values)
        assert ((a, b) == (0, 0)) == all(v is None or v in squares for v in values)


def orbit_checks():
    indices = (-1, 0, 1)
    tests = [({x*x % p for x in range(p)}, p) for p in (8, 3)]
    populations = {}
    for omitted in combinations(CELLS, 2):
        forms = set(CELLS) - set(omitted)
        rows = [i for i in indices if all((i, j) in forms for j in indices)]
        cols = [j for j in indices if all((i, j) in forms for i in indices)]
        assert 1 <= len(rows) <= 2 and 1 <= len(cols) <= 2
        assert len(rows) + len(cols) <= 3
        for squares, p in tests:
            prime = 2 if p == 8 else 3
            accepted = []
            for m, s, d in product(range(p), repeat=3):
                if gcd(m, s, d, prime) != 1:
                    continue
                if all((m + i*s + j*d) % p in squares for i, j in forms):
                    accepted.append((m, s, d))
            assert accepted == [(1, 0, 0)], (omitted, p, accepted)
        pairs = sum({c, (-c[0], -c[1])} <= forms for c in ((1, 0), (0, 1), (1, 1), (1, -1)))
        populations[len(rows), len(cols), (0, 0) in forms, pairs] = (
            populations.get((len(rows), len(cols), (0, 0) in forms, pairs), 0) + 1)
    print("labelled configurations by (complete rows, complete columns, centre kept, opposite pairs)", populations)
    first = {}
    for e in range(1, 66):
        n = sum(q*q == e*e - x*x and 0 < q < x
                for x in range(1, e) if (q := isqrt(e*e - x*x)))
        for count in (2, 3):
            if n >= count:
                first.setdefault(count, e)
    assert first == {2: 25, 3: 65}


def f(u):
    return u * (u*u - 1)


def root_row(u):
    return (u*u - 2*u - 1)/2, (u*u + 1)/2, (u*u + 2*u - 1)/2


def factors(n):
    out = {}
    for p in range(2, isqrt(n) + 1):
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        if p*p > n:
            break
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def bremner_checks():
    def from_roots(a, b, c):
        u = Q((a+b)*(b+c), D)
        scale = Q(b) / root_row(u)[1]
        assert tuple(scale*r for r in root_row(u)) == (a, b, c)
        assert scale*scale*f(u) == D
        return u, scale

    u, A = from_roots(205, 425, -565)
    v, B = from_roots(-23, 373, 527)
    s, t = f(u)*A/B, Q(289)/A
    assert (u, v) == (Q(-7, 11), Q(25, 11))
    assert (s*s, t*t) == (f(u)*f(v), f(u)*Q(M-S-D, D))
    assert f(u) == N * Q(6, 121)**2
    print("Bremner chart (u,v,s,t):", u, v, s, t)

    assert all(y*y == x*(x*x - N*N) for x, y in HALVES)
    P, R = (add(G, G) for G in HALVES)
    assert (P[0], R[0]) == (Q(M*N, D), Q((M+S)*N, D))
    print("doubled marks:", P, R)
    xplus = add(P, R)[0]/N
    xminus = add(P, (R[0], -R[1]))[0]/N
    G = lcm(*(gcd(S, M+j*D) for j in (-1, 0, 1)))
    plus, minus = factors(xplus.denominator), factors(xminus.denominator)
    contents = factors(abs(S) // G)
    local = {p: plus.get(p, 0) - minus.get(p, 0) for p in sorted(plus.keys() | minus.keys() | contents.keys())}
    assert all(abs(v) == 2*(contents.get(p, 0) - (2 if p == 2 else 0)) for p, v in local.items())
    X, Y = P[0]/N, R[0]/N
    arch_B = (X+Y)*(X*Y - 1)
    arch_C_squared = 4*f(X)*f(Y)
    assert (arch_B**2 - arch_C_squared) == (X-Y)**2*(X*Y+1)**2
    assert xplus+xminus == 2*arch_B/(X-Y)**2
    assert all(t // gcd(t, D) > 2**12 for t in (M, M+S))
    assert Q(2*(2*M+S), G) < 2**20
    print("exact Gram abscissae x+/N, x-/N, and G_S:", xplus, xminus, G)
    print("finite-place Gram terms in units of log(p)/4:", local)
    print("left side of (D) > 12 log 2, right side < 10 log 2")


if __name__ == "__main__":
    certificate()
    orbit_checks()
    bremner_checks()
