#!/usr/bin/env python3
"""Finite checks behind the local lemmas of REPORT.md, section 3 (exact, a few seconds).

L1  If x^2, y^2, z^2 are integers in arithmetic progression with common difference d,
    then 3 | d and 4 | d; if x is odd then 8 | d. (Residues modulo 8 and 3 suffice.)
L2  For a primitive seven-square board (gcd(m,S,D) = 1) containing a complete row and a
    complete column of squares: 24 | S, 24 | D and every one of the nine values
    m + iS + jD is 1 mod 24. Finite form checked here: for every (m, S, D) mod 48, not all
    even and not all divisible by 3, such that the six values of the row and the column are
    squares mod 48 and 12 | S, 12 | D (the consequence of L1 for the two progressions),
    the conclusion holds modulo 24.
L3  Every one of the 8 seven-square configurations contains a complete row and a complete
    column (so L2 applies to all of them), and lists which opposite pairs survive.
"""
from itertools import combinations, product

# L1 modulo 8 and modulo 3
for M in (8, 3):
    for x, y, z in product(range(M), repeat=3):
        X, Y, Z = x * x % M, y * y % M, z * z % M
        if (Y - X) % M != (Z - Y) % M:
            continue
        d = (Y - X) % M
        if M == 3:
            assert d == 0
        else:
            assert d % 4 == 0
            if x % 2:
                assert d == 0
print("L1 holds modulo 8 and 3")

# L2 modulo 48: squares mod 48, row i0 and column j0 given
SQ48 = {(r * r) % 48 for r in range(48)}
CELLS = list(product((-1, 0, 1), repeat=2))
for i0, j0 in product((-1, 0, 1), repeat=2):
    for m, S, D in product(range(48), repeat=3):
        if m % 2 == 0 and S % 2 == 0 and D % 2 == 0:
            continue
        if m % 3 == 0 and S % 3 == 0 and D % 3 == 0:
            continue
        row = [(m + i0 * S + j * D) % 48 for j in (-1, 0, 1)]
        col = [(m + i * S + j0 * D) % 48 for i in (-1, 0, 1)]
        if not all(c in SQ48 for c in row + col):
            continue
        # integer progressions of squares: L1 applies to the actual integers; modulo 48
        # it gives 4 | D, 3 | D (row) and 4 | S, 3 | S (column) -- impose them
        if D % 12 or S % 12:
            continue
        assert S % 24 == 0 and D % 24 == 0, (i0, j0, m, S, D)
        assert all((m + i * S + j * D) % 24 == 1 for i, j in CELLS), (i0, j0, m, S, D)
print("L2 holds modulo 48 for every choice of complete row and column")

# L3
def sym():
    out = []
    for swap in (False, True):
        for si, sj in product((1, -1), repeat=2):
            out.append(lambda c, swap=swap, si=si, sj=sj:
                       ((sj * c[1], si * c[0]) if swap else (si * c[0], sj * c[1])))
    return out
seen = set()
PAIRS = {"S": [(1, 0), (-1, 0)], "D": [(0, 1), (0, -1)], "S+D": [(1, 1), (-1, -1)], "S-D": [(1, -1), (-1, 1)]}
for pair in combinations(CELLS, 2):
    if frozenset(pair) in seen:
        continue
    seen |= {frozenset(g(c) for c in pair) for g in sym()}
    keep = set(CELLS) - set(pair)
    rows = [i for i in (-1, 0, 1) if all((i, j) in keep for j in (-1, 0, 1))]
    cols = [j for j in (-1, 0, 1) if all((i, j) in keep for i in (-1, 0, 1))]
    assert rows and cols
    opp = [k for k, v in PAIRS.items() if set(v) <= keep]
    print(sorted(pair), "complete rows", rows, "complete columns", cols,
          "centre kept" if (0, 0) in keep else "centre omitted", "opposite pairs", opp)
