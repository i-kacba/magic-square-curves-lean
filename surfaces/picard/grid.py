"""The nine cell lines of the 3x3 magic square, their crossing points and the
named configurations.  Shared by the scripts of this folder; exact integers only.

Cell (i, j), i, j in {-1, 0, 1}, carries the linear form l = m + i*S + j*D on
the plane with coordinates (m : S : D).  Three cell lines are concurrent iff
the grid points (i, j) are collinear (8 triple points); the other 12 pairs meet
in double points.

Configuration names (6a..6p, 7a..7h, 8a..8c) are those of
surfaces/invariants/configurations.json; Bremner's labels I..XVI of the
six-cell sets follow surfaces/quotients/catalogue.py (Acta Arith. 99 (2001)).
"""
import json
import os
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
IDX = {c: k for k, c in enumerate(CELLS)}

# board layout of the project brief (rows of the printed square)
LAYOUT = [[(1, 0), (-1, -1), (0, 1)],
          [(-1, 1), (0, 0), (1, -1)],
          [(0, -1), (1, 1), (-1, 0)]]


def form(c):
    i, j = CELLS[c]
    return (1, i, j)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def normalize(p):
    from math import gcd
    g = 0
    for x in p:
        g = gcd(g, abs(x))
    p = tuple(x // g for x in p)
    for x in p:
        if x:
            return p if x > 0 else tuple(-y for y in p)
    return p


def _points():
    pts = {}
    for a, b in combinations(range(9), 2):
        p = normalize(cross(form(a), form(b)))
        pts.setdefault(p, set()).update((a, b))
    return {p: frozenset(s) for p, s in pts.items()}


POINTS = _points()                                    # point -> cells through it
TRIPLES = [s for s in POINTS.values() if len(s) == 3]  # the 8 collinear triples
assert len(TRIPLES) == 8 and len(POINTS) == 20


def cellname(c):
    i, j = CELLS[c]
    s = 'm'
    if i:
        s += '+S' if i > 0 else '-S'
    if j:
        s += '+D' if j > 0 else '-D'
    return s


def setname(cells):
    return '{' + ', '.join(cellname(c) for c in sorted(cells)) + '}'


def board(cells):
    return '/'.join(''.join('S' if IDX[c] in cells else '.' for c in row) for row in LAYOUT)


def _d4():
    rot = [IDX[(-j, i)] for (i, j) in CELLS]
    ref = [IDX[(i, -j)] for (i, j) in CELLS]
    G = {tuple(range(9))}
    todo = [tuple(range(9))]
    while todo:
        g = todo.pop()
        for h in (rot, ref):
            k = tuple(h[g[x]] for x in range(9))
            if k not in G:
                G.add(k)
                todo.append(k)
    return sorted(G)


D4 = _d4()
assert len(D4) == 8


def canon(cells):
    return min(tuple(sorted(g[c] for c in cells)) for g in D4)


# Bremner's labels (three NON-square cells in board positions (row, col), 1-based)
_BREMNER = {
    'I': [(2, 3), (3, 2), (3, 3)], 'II': [(1, 1), (2, 2), (3, 3)],
    'III': [(2, 1), (2, 2), (2, 3)], 'IV': [(1, 1), (1, 3), (3, 2)],
    'V': [(1, 1), (1, 2), (1, 3)], 'VI': [(1, 1), (1, 3), (3, 3)],
    'VII': [(1, 1), (1, 2), (3, 2)], 'VIII': [(1, 1), (2, 1), (3, 2)],
    'IX': [(1, 1), (1, 2), (2, 2)], 'X': [(1, 1), (1, 2), (3, 1)],
    'XI': [(1, 1), (1, 2), (3, 3)], 'XII': [(1, 1), (1, 3), (2, 2)],
    'XIII': [(1, 1), (2, 3), (3, 2)], 'XIV': [(1, 2), (2, 1), (3, 2)],
    'XV': [(1, 1), (2, 2), (2, 3)], 'XVI': [(1, 2), (2, 1), (2, 2)],
}
ROMAN = list(_BREMNER)


def bremner_label(six):
    for lab, pos in _BREMNER.items():
        nonsq = {IDX[LAYOUT[r - 1][c - 1]] for r, c in pos}
        if canon(set(range(9)) - nonsq) == canon(six):
            return lab
    raise ValueError(six)


def load_configurations():
    """name -> frozenset of cell indices, from the geometry track's file."""
    path = os.path.join(HERE, '..', 'invariants', 'configurations.json')
    with open(path) as fh:
        data = json.load(fh)
    out = {}
    for c in data['configurations']:
        out[c['name']] = frozenset(IDX[tuple(x)] for x in c['cells'])
    return out


def triples_in(cells):
    return [t for t in TRIPLES if t <= set(cells)]


if __name__ == '__main__':
    conf = load_configurations()
    for name, A in conf.items():
        if len(A) == 6:
            print(name, board(A), bremner_label(A), len(triples_in(A)))
