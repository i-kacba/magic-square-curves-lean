"""The nine cell lines of the 3x3 magic square and their symmetries.

Cell (i, j), i, j in {-1, 0, 1}, carries the linear form l = m + i*S + j*D on
the plane of magic squares with coordinates (m : S : D).  In the dual plane the
cells are the grid points (1 : i : j); three cell lines are concurrent iff the
three grid points are collinear.

Shared by the scripts of this folder.  Exact integer arithmetic only.
"""
from itertools import combinations

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
IDX = {c: k for k, c in enumerate(CELLS)}
FULL = (1 << 9) - 1

# Board layout (project brief): rows of the printed square.
LAYOUT = [[(1, 0), (-1, -1), (0, 1)],
          [(-1, 1), (0, 0), (1, -1)],
          [(0, -1), (1, 1), (-1, 0)]]


def form(c):
    """Coefficients of the cell line l_c on (m, S, D)."""
    i, j = CELLS[c]
    return (1, i, j)


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def normalize(p):
    from math import gcd
    g = 0
    for x in p:
        g = gcd(g, abs(x))
    p = tuple(x // g for x in p)
    for x in p:
        if x != 0:
            if x < 0:
                p = tuple(-y for y in p)
            break
    return p


# Crossing points of the arrangement: point -> bitmask of the lines through it.
def crossing_points():
    pts = {}
    for a, b in combinations(range(9), 2):
        p = normalize(cross(form(a), form(b)))
        pts.setdefault(p, 0)
        pts[p] |= (1 << a) | (1 << b)
    return pts


POINTS = crossing_points()
TRIPLE = {p: m for p, m in POINTS.items() if bin(m).count('1') == 3}
DOUBLE = {p: m for p, m in POINTS.items() if bin(m).count('1') == 2}
assert len(TRIPLE) == 8 and len(DOUBLE) == 12 and max(bin(m).count('1') for m in POINTS.values()) == 3


# The dihedral group of the board acting on the grid (i, j) linearly:
# transposition of the board is (i, j) -> (i, -j), rotation is (i, j) -> (-j, i).
def _gens():
    rot = [IDX[(-j, i)] for (i, j) in CELLS]
    ref = [IDX[(i, -j)] for (i, j) in CELLS]
    return rot, ref


def group():
    rot, ref = _gens()
    ident = list(range(9))
    G = {tuple(ident)}
    frontier = [tuple(ident)]
    while frontier:
        new = []
        for g in frontier:
            for h in (rot, ref):
                k = tuple(h[g[x]] for x in range(9))
                if k not in G:
                    G.add(k)
                    new.append(k)
        frontier = new
    return sorted(G)


D4 = group()
assert len(D4) == 8


def act(g, mask):
    out = 0
    for c in range(9):
        if mask >> c & 1:
            out |= 1 << g[c]
    return out


def bits(mask):
    return [c for c in range(9) if mask >> c & 1]


def popcount(mask):
    return bin(mask).count('1')


def cellname(c):
    i, j = CELLS[c]
    s = 'm'
    if i:
        s += '+S' if i > 0 else '-S'
    if j:
        s += '+D' if j > 0 else '-D'
    return s


def setname(mask):
    return '{' + ', '.join(cellname(c) for c in bits(mask)) + '}'


def board_picture(mask):
    """3x3 picture of a cell set in board layout ('#' = in the set)."""
    rows = []
    for row in LAYOUT:
        rows.append(''.join('#' if mask >> IDX[c] & 1 else '.' for c in row))
    return '/'.join(rows)


def canon_set(mask):
    return min(act(g, mask) for g in D4)


def orbit_reps(k):
    reps = {}
    for comb in combinations(range(9), k):
        m = sum(1 << c for c in comb)
        reps.setdefault(canon_set(m), []).append(m)
    return reps


if __name__ == '__main__':
    for k in (6, 7, 8, 9):
        print(k, len(orbit_reps(k)))
    for p, m in sorted(TRIPLE.items()):
        print('triple', p, setname(m))
    for p, m in sorted(DOUBLE.items()):
        print('double', p, setname(m))
