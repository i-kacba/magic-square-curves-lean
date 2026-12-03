"""Independent split-coordinate scan of the S3 systems at 7, with the 7d follow-up."""

import json
from collections import Counter
from itertools import combinations, product
from math import prod
from sys import argv

import numpy as np
from sympy import Matrix

from audit_patterns import ROOT


MONOMIALS = tuple((a, b, 3-a-b) for a in range(3, -1, -1) for b in range(3-a, -1, -1))
DATA = ROOT / 'search/low-degree'
FOCUS = ((0, 1), (1, 0), (1, 1))


def projective(p, n):
    for i in range(n):
        for tail in product(range(p), repeat=n - i - 1):
            yield (0,) * i + (1,) + tail


def restrictions(diagonal, p):
    P = next(A for A in projective(p, 3) if sum(a*x*x for a, x in zip(diagonal, A)) % p == 0)
    i, j = [i for i in range(3) if i != P.index(1)]
    Q = np.array([diagonal[i], 0, diagonal[j]])
    coordinate = np.array(P)[:, None] * Q[None, :]
    coordinate[i, :2] -= 2 * np.array([diagonal[i]*P[i], diagonal[j]*P[j]])
    coordinate[j, 1:] -= 2 * np.array([diagonal[i]*P[i], diagonal[j]*P[j]])
    columns = []
    for exponents in MONOMIALS:
        coeffs = np.array([1])
        for form, degree in zip(coordinate, exponents):
            for _ in range(degree):
                coeffs = np.convolve(coeffs, form) % p
        columns.append(coeffs)
    return np.array(columns, dtype=np.int64).T


def solution_space(A, values, p):
    """All F satisfying the first conic restriction and the rank-two vertex equations."""
    m, n = A.shape
    operations = np.eye(m, dtype=np.int64)
    pivots = []
    for j in range(n):
        i = len(pivots)
        row = next((r for r in range(i, m) if A[r, j]), None)
        if row is None:
            continue
        A[[i, row]], operations[[i, row]] = A[[row, i]], operations[[row, i]]
        inv = pow(int(A[i, j]), -1, p)
        A[i], operations[i] = A[i] * inv % p, operations[i] * inv % p
        others = A[:, j].copy()
        others[i] = 0
        A = (A - others[:, None] * A[i]) % p
        operations = (operations - others[:, None] * operations[i]) % p
        pivots.append(j)
    n_pivots = len(pivots)
    rhs = values @ operations.T % p
    rhs = rhs[(rhs[:, n_pivots:] == 0).all(axis=1)]
    solutions = np.zeros((len(rhs), n), dtype=np.int64)
    solutions[:, pivots] = rhs[:, :n_pivots]
    free = [j for j in range(n) if j not in pivots]
    choices = np.array(list(product(range(p), repeat=len(free))), dtype=np.int64)
    kernel = np.zeros((len(choices), n), dtype=np.int64)
    kernel[:, free] = choices
    kernel[:, pivots] = -choices @ A[:n_pivots, free].T % p
    return ((solutions[:, None, :] + kernel[None, :, :]) % p).reshape(-1, n)


def pair_filter(F, diagonal, p):
    z = diagonal.index(0)
    x, y = [i for i in range(3) if i != z]
    tau = -diagonal[y] * pow(diagonal[x], -1, p) % p
    # Restrict to (x,y,z) = (sqrt(tau)*u,u,v) in the quadratic algebra.
    coefficients = np.zeros((F.shape[0], 4, 2), dtype=np.int64)
    for j, powers in enumerate(MONOMIALS):
        e = powers[x]
        coefficients[:, 3-powers[z], e % 2] += F[:, j] * (tau ** (e // 2))
    coefficients %= p

    def multiply(left, right):
        a, b = left.T
        c, d = right.T
        return np.stack((a*c + tau*b*d, a*d+b*c), axis=1)

    _, a, b, c = coefficients.transpose(1, 0, 2)
    discriminant = (multiply(b, b) - 4*multiply(a, c)) % p
    return (discriminant == 0).all(axis=1) & (coefficients != 0).any(axis=(1, 2))


def smooth(F, p):
    points = tuple(projective(p, 3))
    zeros = 0
    for P in points:
        if sum(c * prod(x**e for x, e in zip(P, a)) for c, a in zip(F, MONOMIALS)) % p:
            continue
        zeros += 1
        if all(sum(c*a[i]*prod(P[j]**(a[j]-(i == j)) for j in range(3))
                   for c, a in zip(F, MONOMIALS) if a[i]) % p == 0 for i in range(3)):
            return False
    return (zeros-p-1)**2 <= 4*p


def square_data(p):
    squares = np.array([np.convolve(g, g) % p for g in projective(p, 4)], dtype=np.int64)
    powers = np.array([p**i for i in range(7)], dtype=np.int64)
    allowed = np.zeros(p**7, dtype=bool)
    for scale in range(1, p):
        allowed[(scale * squares % p) @ powers] = True
    allowed[0] = True
    return squares, powers, allowed


def solve(diagonals, p, precomputed):
    squares, powers, allowed = precomputed
    full = [restrictions(coeffs, p) for coeffs in diagonals if all(coeffs)]
    pairs = [coeffs for coeffs in diagonals if not all(coeffs)]
    assert full and all(coeffs.count(0) == 1 for coeffs in pairs)
    vertices = [MONOMIALS.index(tuple(3 * (i == coeffs.index(0)) for i in range(3))) for coeffs in pairs]
    condition = np.vstack([full[0], np.eye(10, dtype=np.int64)[vertices]])
    desired = np.column_stack([squares, np.zeros((len(squares), len(vertices)), dtype=np.int64)])
    F = solution_space(condition, desired, p)
    for R in full[1:]:
        F = F[allowed[(F @ R.T % p) @ powers]]
    for coeffs in pairs:
        F = F[pair_filter(F, coeffs, p)]
    candidates = set()
    for f in F:
        coeffs = tuple(map(int, f))
        factor = pow(next(a for a in coeffs if a), -1, p)
        candidates.add(tuple(a*factor % p for a in coeffs))
    return len(candidates), {f for f in candidates if smooth(f, p)}


def grid_systems(p):
    rows = json.loads((ROOT / 'surfaces/invariants/configurations.json').read_text())['configurations']
    for row in rows:
        if row['k'] != 7:
            continue
        cells = sorted(map(tuple, row['cells']))
        for basis in combinations(cells, 3):
            M = Matrix([(1, *c) for c in basis])
            if not M.det():
                continue
            coords = [tuple(Matrix([[1, *c]]) * M.inv()) for c in cells if c not in basis]
            assert all(int(x.q) % p for A in coords for x in A)
            diagonals = [tuple(int(x.p) * pow(int(x.q), -1, p) % p for x in A) for A in coords]
            assert [sum(x == 0 for x in A) for A in coords] == [A.count(0) for A in diagonals]
            yield row['name'], basis, diagonals


def invariant(f):
    return any(len({exponents[i] % 2 for c, exponents in zip(f, MONOMIALS) if c}) == 1 for i in range(3))


def sign_orbit(f, p):
    out = set()
    for signs in product((-1, 1), repeat=3):
        g = tuple(c * prod(s**e for s, e in zip(signs, exponents)) % p
                  for c, exponents in zip(f, MONOMIALS))
        scale = pow(next(a for a in g if a), -1, p)
        out.add(tuple(scale*a % p for a in g))
    return out


def main():
    saved = {(r['config'], tuple(map(tuple, r['basis']))): r
             for r in json.loads((DATA / 'sextic_s3_scan_p7.json').read_text())}
    systems = list(grid_systems(7))
    assert {(name, b) for name, b, _ in systems} == set(saved) and len(systems) == 253
    counts = Counter(name for name, _, _ in systems)
    print('Nonconcurrent bases:', counts, flush=True)
    precomputed = square_data(7)
    noninvariant = []
    seed = (0, 1, 1, 0, 2, 3, 6, 4, 1, 4)
    mirror = ((0, -1), (1, -1), (1, 0))
    reflected = tuple(seed[MONOMIALS.index((a, c, b))] for a, b, c in MONOMIALS)
    expected_moving = {FOCUS: sign_orbit(seed, 7), mirror: sign_orbit(reflected, 7)}
    for name, basis, diagonals in systems:
        if '--one' in argv and (name, basis) != ('7d', FOCUS):
            continue
        candidates, good = solve(diagonals, 7, precomputed)
        entry = saved[name, basis]
        assert candidates == entry['candidates'] and good == set(map(tuple, entry['smooth'])), (name, basis)
        moving = {f for f in good if not invariant(f)}
        assert moving == (expected_moving.get(basis, set()) if name == '7d' else set())
        if moving:
            noninvariant.append((name, basis, len(moving)))
    print('Matched all requested mod-7 records. Non-sign-invariant cases:', noninvariant, flush=True)
    if '--follow-up' in argv:
        for p in (11, 13):
            diagonals = next(q for n, b, q in grid_systems(p) if (n, b) == ('7d', FOCUS))
            candidates, good = solve(diagonals, p, square_data(p))
            assert candidates == 0 and not good
            print('7d focus basis modulo', p, 'has no solution in the same scan.', flush=True)


if __name__ == '__main__':
    main()
