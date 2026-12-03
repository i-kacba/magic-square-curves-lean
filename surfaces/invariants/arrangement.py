"""Exact combinatorics of the nine cell lines of 3x3 magic squares.

Coordinates on the plane of magic squares: (m : S : D).  Cell c = (i, j) with
i, j in {-1, 0, 1} carries the linear form  l_c = m + i*S + j*D, so a line is
the integer vector (1, i, j) of its coefficients.  Board layout (project brief
convention):

    m+S     m-S-D   m+D          (1,0)   (-1,-1)  (0,1)
    m-S+D   m       m+S-D   =    (-1,1)  (0,0)    (1,-1)
    m-D     m+S+D   m-S          (0,-1)  (1,1)    (-1,0)

Everything here is exact integer / rational arithmetic.
"""
from fractions import Fraction
from itertools import combinations

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]  # fixed order, 9 cells

# board position (row, col) -> cell (i, j)
BOARD = {
    (0, 0): (1, 0), (0, 1): (-1, -1), (0, 2): (0, 1),
    (1, 0): (-1, 1), (1, 1): (0, 0), (1, 2): (1, -1),
    (2, 0): (0, -1), (2, 1): (1, 1), (2, 2): (-1, 0),
}
CELL_TO_BOARD = {v: k for k, v in BOARD.items()}


def form(c):
    """Coefficient vector (of m, S, D) of the cell line l_c."""
    i, j = c
    return (1, i, j)


def evaluate(c, P):
    i, j = c
    m, S, D = P
    return m + i * S + j * D


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def det3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def normalize(v):
    """Primitive integer representative with first nonzero coordinate positive."""
    from math import gcd
    v = [Fraction(x) for x in v]
    den = 1
    for x in v:
        den = den * x.denominator // gcd(den, x.denominator)
    w = [int(x * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    w = [x // g for x in w]
    for x in w:
        if x != 0:
            if x < 0:
                w = [-y for y in w]
            break
    return tuple(w)


# --- symmetries ---------------------------------------------------------------
# The board symmetries act on (i, j) as the dihedral group of the square,
# fixing the centre.  rot: (i, j) -> (-j, i) is the 90-degree board rotation,
# tr: (i, j) -> (i, -j) is the board transpose (see BOARD above).

def rot(c):
    i, j = c
    return (-j, i)


def tr(c):
    i, j = c
    return (i, -j)


def dihedral_group():
    """The 8 board symmetries as 2x2 integer matrices acting on (i, j)."""
    mats = []
    g = ((1, 0), (0, 1))
    r = ((0, -1), (1, 0))
    t = ((1, 0), (0, -1))

    def mul(a, b):
        return tuple(tuple(sum(a[x][z] * b[z][y] for z in range(2)) for y in range(2)) for x in range(2))
    elems = {g}
    frontier = [g]
    while frontier:
        new = []
        for a in frontier:
            for b in (r, t):
                p = mul(a, b)
                if p not in elems:
                    elems.add(p)
                    new.append(p)
        frontier = new
    return sorted(elems)


def act(mat, c):
    i, j = c
    return (mat[0][0] * i + mat[0][1] * j, mat[1][0] * i + mat[1][1] * j)


# --- intersection points of the full arrangement --------------------------------

def intersection_points(cells=CELLS):
    """Dict: normalized point (m, S, D) -> sorted tuple of cells whose lines pass through it."""
    pts = {}
    for a, b in combinations(cells, 2):
        P = normalize(cross(form(a), form(b)))
        pts.setdefault(P, set()).update((a, b))
    return {P: tuple(sorted(s)) for P, s in pts.items()}


def subarrangement(A):
    """Combinatorics of the sub-arrangement of the lines of the cells in A.

    Returns dict with the multiple points (point -> cells of A through it),
    the numbers t2, t3 (and higher if any), f0, f1.
    """
    A = sorted(A)
    pts = intersection_points(A)
    t = {}
    for P, cs in pts.items():
        t[len(cs)] = t.get(len(cs), 0) + 1
    f0 = sum(t.values())
    f1 = sum(r * n for r, n in t.items())
    return {"points": pts, "t": t, "f0": f0, "f1": f1}


def grid_lines():
    """The 8 collinear triples of the 3x3 grid (= triple points of the arrangement)."""
    out = []
    for a, b, c in combinations(CELLS, 3):
        if det3((1,) + a, (1,) + b, (1,) + c) == 0:
            out.append((a, b, c))
    return out


def relations(A):
    """Integer basis (rows) of the linear relations sum_c r_c l_c = 0 among the forms of A.

    X_A is the complete intersection  sum_c r_c x_c^2 = 0  (one quadric per row) in P^(k-1)."""
    import sympy
    M = sympy.Matrix([list(form(c)) for c in A]).T  # 3 x k
    rows = []
    for v in M.nullspace():
        den = sympy.ilcm(*[x.q for x in v])
        rows.append([int(x * den) for x in v])
    return rows


def board_picture(A):
    """3x3 board picture: 'S' for a cell in A (required square), '.' otherwise."""
    rows = []
    for r in range(3):
        rows.append("".join("S" if BOARD[(r, c)] in A else "." for c in range(3)))
    return "/".join(rows)


if __name__ == "__main__":
    pts = intersection_points()
    t = {}
    for P, cs in pts.items():
        t[len(cs)] = t.get(len(cs), 0) + 1
    print("points of the nine-line arrangement by multiplicity:", t)
    print("grid lines (collinear triples):", len(grid_lines()))
    print("dihedral group order:", len(dihedral_group()))
