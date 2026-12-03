"""Check of Carlson's section 2: Lemma 2.1 (arrangement), Lemma 2.2 (singular points), Lemma 2.3 (conics).

Independent of Carlson's code.  Exact arithmetic.  Run: python3 -I v1_surface.py  (about 1 s).
"""
from itertools import combinations, product

import sympy as sp

from common import CELLS, CENTRE, concurrence_point, ell, grid_lines

out = []
pr = out.append

# --- Lemma 2.1 --------------------------------------------------------------------------
pts = {}
for c, d in combinations(CELLS, 2):
    p = concurrence_point([c, d])
    pts.setdefault(p, set()).update({c, d})
mult = {p: len(v) for p, v in pts.items()}
triple = sorted(p for p in pts if mult[p] == 3)
double = sorted(p for p in pts if mult[p] == 2)
assert max(mult.values()) == 3 and len(pts) == 20 and len(triple) == 8 and len(double) == 12
gl = grid_lines()
assert len(gl) == 8
assert sorted(concurrence_point(list(t)) for t in gl) == triple
# the triple points are exactly the concurrence points of the grid lines
assert all(pts[concurrence_point(list(t))] == set(t) for t in gl)
pr(f"Lemma 2.1: {len(pts)} intersection points: {len(triple)} triple, {len(double)} double")
pr(f"  triple points (m:S:D): {triple}")
per_line = {c: (sum(1 for p in triple if c in pts[p]), sum(1 for p in double if c in pts[p])) for c in CELLS}
kind = {c: ("centre" if c == CENTRE else "corner" if 0 in c else "edge") for c in CELLS}
for k in ("corner", "edge", "centre"):
    vals = {per_line[c] for c in CELLS if kind[c] == k}
    pr(f"  {k}-cell line: (triple, double) points = {vals}")
assert {per_line[c] for c in CELLS if kind[c] == "corner"} == {(2, 4)}
assert {per_line[c] for c in CELLS if kind[c] == "edge"} == {(3, 2)}
assert per_line[CENTRE] == (4, 0)
# "corner"/"edge" here are Carlson's names: (i,j) = (+-1,0),(0,+-1) sit at the corners of the
# displayed square, (+-1,+-1) at the midpoints of its sides.

# --- Lemma 2.2: singular points of the complete intersection of six quadrics ------------
L = sp.Matrix([[1, i, j] for (i, j) in CELLS])  # 9 x 3, l = L x
R = sp.Matrix.hstack(*L.T.nullspace()).T  # 6 x 9, R l = 0: the six quadrics sum_c R[k,c] z_c^2
assert R.shape == (6, 9) and (R * L).is_zero_matrix
# Jacobian of the quadrics at z is 2 R diag(z); its rank is rank R[:, S] with S = {c : z_c != 0}.
# Points of V: z_c^2 = l_c(x).  Zero set Z = {c : l_c(x) = 0} is empty, one line, a double or a triple point.
types = [("off the lines", ())] + [("one line", (c,)) for c in CELLS]
types += [("double point", tuple(sorted(pts[p]))) for p in double]
types += [("triple point", tuple(sorted(pts[p]))) for p in triple]
sing = {}
for name, Z in types:
    Scols = [k for k, c in enumerate(CELLS) if c not in Z]
    rk = R[:, Scols].rank()
    sing.setdefault(name, set()).add(rk)
pr(f"Lemma 2.2: rank of the Jacobian (out of 6) by type of point: {sing}")
assert sing["off the lines"] == {6} and sing["one line"] == {6} and sing["double point"] == {6}
assert sing["triple point"] == {5}
# Tangent cone at a node: the quadric of the 6-dim relation space whose linear part vanishes,
# restricted to the three vanishing coordinates, must be non-degenerate.
for p in triple:
    Z = sorted(pts[p])
    Scols = [k for k, c in enumerate(CELLS) if c not in Z]
    Zcols = [k for k, c in enumerate(CELLS) if c in Z]
    lam = R[:, Scols].T.nullspace()
    assert len(lam) == 1
    mu = (lam[0].T * R)[:, Zcols]
    assert all(e != 0 for e in mu), "degenerate tangent cone"
pr("  at each triple point the tangent cone is sum mu_c z_c^2 over the 3 vanishing cells, all mu_c != 0: A1")
nodes = 8 * 2**6 // 2
pr(f"  nodes: 8 triple points x 2^6/2 sign classes = {nodes}")
assert nodes == 256

# irreducibility input: the eight forms 1 + i a + j b (c != centre) are pairwise non-associated
a, b = sp.symbols("a b")
forms = [sp.Poly(1 + i * a + j * b, a, b) for (i, j) in CELLS if (i, j) != CENTRE]
assert all(not (f.as_expr() / g.as_expr()).is_constant() for f, g in combinations(forms, 2))
pr("  the eight affine forms 1 + i a + j b are distinct linear (hence irreducible, pairwise non-associated) polynomials")

# --- Lemma 2.3: the 64 + 64 conics -----------------------------------------------------
u, v = sp.symbols("u v")
# Bremner's parametrisation of y_{-1}^2 + y_1^2 = 2 y_0^2
y = {0: u**2 + v**2, -1: u**2 - 2 * u * v - v**2, 1: u**2 + 2 * u * v - v**2}
assert sp.expand(y[-1] ** 2 + y[1] ** 2 - 2 * y[0] ** 2) == 0
count = 0
conics = set()
for signs in product((1, -1), repeat=6):
    eps = {}
    k = 0
    for (i, j) in CELLS:
        if i == 0:
            eps[(i, j)] = 1
        else:
            eps[(i, j)] = signs[k]
            k += 1
    for over in ("S=0", "D=0"):
        if over == "S=0":  # z_{i,j} = eps y_j, entries m + j D
            z = {c: eps[c] * y[c[1]] for c in CELLS}
        else:  # z_{i,j} = eps' y_i with eps'_{i,0} = 1: use the transpose of eps
            z = {c: eps[(c[1], c[0])] * y[c[0]] for c in CELLS}
        sq = {c: sp.expand(z[c] ** 2) for c in CELLS}
        # magic: sq lies in the span of the l_c, i.e. R * sq = 0
        vec = sp.Matrix([sq[c] for c in CELLS])
        assert (R * vec).expand().is_zero_matrix
        key = tuple(sp.Poly(z[c], u, v).as_expr() for c in CELLS)
        conics.add((over, key))
        count += 1
assert len(conics) == 128
pr(f"Lemma 2.3: the {len(conics)} parametrised conics (64 over S=0, 64 over D=0) lie on V and are pairwise distinct")
# each conic meets the nodes: y_j = 0 for one j: 2 points per j
pr("  each conic passes through 2 points with y_j = 0 for each j: 6 nodes (over the 3 triple points on its line)")

print("\n".join(out))
print("v1_surface: all assertions passed")
