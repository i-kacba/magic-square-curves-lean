"""Exact re-check of the two example boards quoted in prior/squares/REPORT.md.

1. Bremner's seven-square board at (m:S:D) = (180625 : -41496 : 138600):
   all eight lines sum to 541875, entries distinct and positive, exactly seven squares,
   the non-square cells are (i, j) = (-1, 0) and (-1, 1).
2. The quartic-field control at (m:S:D) = (425 : 104 : 304): eight lines sum to 1275,
   entries distinct and positive, five squares over Q; the entries become squares over
   Q(sqrt 17) except 321, and all nine are squares over Q(sqrt 17, sqrt 321)
   (checked through square classes: an entry is a square in that field iff its
   squarefree part lies in {1, 17, 321, 17*321}, given it is a positive rational).

Run from the repository root:  .venv/bin/python -B prior/squares/scripts/check_examples.py
"""
from math import isqrt

LAYOUT = [[(1, 0), (-1, -1), (0, 1)], [(-1, 1), (0, 0), (1, -1)], [(0, -1), (1, 1), (-1, 0)]]


def board(m, S, D):
    return [[m + i * S + j * D for i, j in row] for row in LAYOUT]


def lines(g):
    rows = [sum(r) for r in g]
    cols = [sum(g[k][c] for k in range(3)) for c in range(3)]
    return rows + cols + [g[0][0] + g[1][1] + g[2][2], g[0][2] + g[1][1] + g[2][0]]


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def squarefree_part(n):
    out, p = 1, 2
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
        if n % p == 0:
            out *= p
            n //= p
        p += 1
    return out * n


def check(m, S, D, total):
    g = board(m, S, D)
    flat = [x for r in g for x in r]
    assert set(lines(g)) == {total}
    assert len(set(flat)) == 9 and min(flat) > 0
    return g, flat


g, flat = check(180625, -41496, 138600, 541875)
non = [ij for r in LAYOUT for ij in r if not is_square(180625 + ij[0] * -41496 + ij[1] * 138600)]
assert sum(map(is_square, flat)) == 7 and sorted(non) == [(-1, 0), (-1, 1)]
print('Bremner ok:', g, 'non-square cells', non)

g, flat = check(425, 104, 304, 1275)
classes = [squarefree_part(x) for x in flat]
assert sum(c == 1 for c in classes) == 5
assert sum(c in (1, 17) for c in classes) == 8
assert all(c in (1, 17, 321, 17 * 321) for c in classes)
print('quartic-field control ok:', g, 'square classes', classes)
