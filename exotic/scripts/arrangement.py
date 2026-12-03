"""Exact combinatorics of the nine cell lines m + iS + jD = 0 (exotic track).

Checks, all with exact rational arithmetic (sympy):
  1. the intersection lattice of the nine cell lines (multiple points and their multiplicities);
  2. the same for the B3 reflection arrangement and for the image of the cell lines under the
     substitution (m, a, b) -> (m + a, m - a, b) recorded in the owner's earlier squares attack;
  3. Hirzebruch's Chern numbers of the uniform Kummer covers of degree n^8 of the cell arrangement
     (3 c2 - c1^2 never vanishes, so none is a ball quotient);
  4. all six-subsets of the grid {-1,0,1}^2 lying on a smooth conic (dually: six cell lines tangent to
     a conic), the seven- and eight-square configurations containing them, and the cell lines that pass
     through three nodes of such a six-line arrangement.
Run:  REPO/.venv/bin/python exotic/scripts/arrangement.py
"""
from itertools import combinations
from sympy import Matrix, Rational, symbols, expand, factor

GRID = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def lines_meet(lines):
    """Multiple points of a list of lines given by coefficient triples; returns {point: set(indices)}."""
    pts = {}
    for a, b in combinations(range(len(lines)), 2):
        p = Matrix(lines[a]).cross(Matrix(lines[b]))
        # normalise projectively
        k = next(x for x in p if x != 0)
        p = tuple(Rational(x) / k for x in p)
        pts.setdefault(p, set()).update({a, b})
    return pts


def lattice_signature(lines):
    pts = lines_meet(lines)
    sig = {}
    for p, s in pts.items():
        sig[len(s)] = sig.get(len(s), 0) + 1
    return dict(sorted(sig.items())), pts


cell_lines = [(1, i, j) for (i, j) in GRID]  # coefficients of (m, S, D)
sig_cells, pts_cells = lattice_signature(cell_lines)
print("cell arrangement: multiplicity -> number of points:", sig_cells)

b3 = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]
sig_b3, _ = lattice_signature(b3)
print("B3 arrangement:              multiplicity -> number of points:", sig_b3)

# substitution x = m + a, y = m - a, z = b:  m = (x+y)/2, a = (x-y)/2, b = z.
# a line  m + i a + j b = 0  becomes  (1+i)/2 x + (1-i)/2 y + j z = 0.
subst = [(Rational(1 + i, 2), Rational(1 - i, 2), j) for (i, j) in GRID]
sig_sub, _ = lattice_signature(subst)
print("cell lines after (m,a,b)->(m+a,m-a,b):", sig_sub, " (projective invariant, as it must be)")
print("  lines:", [tuple(map(str, l)) for l in subst])
assert sig_cells == {2: 12, 3: 8} and sig_b3 == {2: 6, 3: 4, 4: 3}

# Hirzebruch (Arrangements of lines and algebraic surfaces, 1983): Kummer cover of degree n^(k-1),
# points of multiplicity >= 3 blown up.  t_r = number of r-fold points, f0 = sum t_r, f1 = sum r t_r.
n = symbols('n')
k, t2, t3 = 9, sig_cells[2], sig_cells[3]
f0, f1 = t2 + t3, 2 * t2 + 3 * t3
c2 = n**2 * (3 - 2 * k + f1 - f0) + 2 * n * (k - f1 + f0) + f1 - t2
c1sq = n**2 * (-5 * k + 9 + 3 * f1 - 4 * f0) + 4 * n * (k - f1 + f0) + f1 - f0 + k + t2
print("c2/n^6 =", expand(c2), "  c1^2/n^6 =", expand(c1sq), "  (3c2-c1^2)/n^6 =", factor(expand(3 * c2 - c1sq)))
assert c2.subs(n, 2) * 2**6 == 768 and c1sq.subs(n, 2) * 2**6 == 576  # Auel-Singer, Theorem 2
disc = 38**2 - 4 * 11 * 59
print("discriminant of 11n^2 - 38n + 59 =", disc, "< 0: 3c2 > c1^2 for every n, no uniform ball quotient")
# sanity: Hirzebruch's own equality cases
for name, (kk, tt) in {"complete quadrilateral n=5": (6, {2: 3, 3: 4}), "Hesse n=3": (12, {2: 12, 4: 9})}.items():
    F0 = sum(tt.values()); F1 = sum(r * v for r, v in tt.items()); T2 = tt.get(2, 0)
    nn = 5 if kk == 6 else 3
    C2 = nn**2 * (3 - 2 * kk + F1 - F0) + 2 * nn * (kk - F1 + F0) + F1 - T2
    C1 = nn**2 * (-5 * kk + 9 + 3 * F1 - 4 * F0) + 4 * nn * (kk - F1 + F0) + F1 - F0 + kk + T2
    print(f"  check {name}: c1^2 = 3 c2 ? {C1 == 3 * C2}")

# grid lines (collinear triples of grid points = triple points of the cell arrangement)
GRID_LINES = [s for s in combinations(GRID, 3)
              if Matrix([[1, *p] for p in s]).det() == 0]
assert len(GRID_LINES) == 8


def on_smooth_conic(six):
    rows = [[x * x, x * y, y * y, x, y, 1] for (x, y) in six]
    M = Matrix(rows)
    if M.rank() == 6:
        return None
    c = M.nullspace()[0]
    a, b, cc, d, e, f = c
    Q = Matrix([[a, b / 2, d / 2], [b / 2, cc, e / 2], [d / 2, e / 2, f]])
    return c if Q.det() != 0 else None


conic_sets = []
for six in combinations(GRID, 6):
    if any(set(l) <= set(six) for l in GRID_LINES):
        continue  # three collinear points: the conic would be degenerate
    c = on_smooth_conic(six)
    if c is not None:
        conic_sets.append((six, c))
print("six-subsets of the grid on a smooth conic:", len(conic_sets))
x, y = symbols('x y')
for six, c in conic_sets:
    eq = expand(c[0] * x**2 + c[1] * x * y + c[2] * y**2 + c[3] * x + c[4] * y + c[5])
    rest = [p for p in GRID if p not in six]
    print("  ", six, " conic:", factor(eq), "= 0;  missing cells:", rest)
    # nodes of the six-line arrangement = pairs of the six; a cell line L_c passes through the node of
    # the pair {p, q} iff c, p, q are collinear in the grid.
    for c0 in rest:
        nodes = [pq for pq in combinations(six, 2) if Matrix([[1, *c0], [1, *pq[0]], [1, *pq[1]]]).det() == 0]
        print(f"     seventh cell {c0}: passes through {len(nodes)} nodes {nodes}")

# the known example: non-square cells (-1,0), (-1,1)
bremner_seven = [p for p in GRID if p not in [(-1, 0), (-1, 1)]]
inside = [six for six, _ in conic_sets if set(six) <= set(bremner_seven)]
print("conic six-sets inside the seven square cells of the known example:", inside)
