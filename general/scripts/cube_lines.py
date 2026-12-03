"""Lines in the base of the semi-magic cube fourfold whose lifts have genus <= 1.

Setting (general/CUBES.md section 2).  A 3x3 additive grid has cells M_rs = P_r + Q_s
(r, s in {0,1,2}); its value space is P^4 = P(F^6 / F(1,1,1,-1,-1,-1)).  Put u_r = P_r,
u_{3+s} = -Q_s, so M_rs = u_r - u_{3+s}: the nine cell hyperplanes form the graphic
arrangement of K_{3,3} (rows = vertices 0,1,2; columns = vertices 3,4,5).

A line l in P^4 is a 3-dimensional subspace U of F^6 containing (1,...,1).  Choosing a basis
(1, alpha, beta) of U attaches to every vertex v a point w_v = (alpha_v, beta_v) of the affine
plane, well defined up to affine transformations.  On l, with coordinates (X : Y), the cell form
is M_rs = <w_r - w_s, (X, Y)>.  Hence:
  * M_rs vanishes identically on l  iff  w_r = w_s;
  * otherwise M_rs vanishes at exactly one point of l, given by the DIRECTION of w_r - w_s;
  * B(l) = number of distinct points of l where some non-identically-zero cell vanishes
         = number of distinct directions among the non-zero vectors w_r - w_s.
By the genus criterion (general/FRAMEWORK.md, Theorem 2.1) every component of the lift of l
to the cube fourfold has genus 0 if B = 2 and genus 1 if B = 3, and genus >= 2 if B >= 4.
Up to GL_2, three distinct directions are (1,0), (0,1), (1,1).  We enumerate all colourings
c : cells -> {0,1,2,3} (0 = identically zero cell, i = direction delta_i), solve the linear
conditions exactly, keep colourings realised exactly by the generic member of their solution
space, reduce modulo the symmetries (Aut K_{3,3} x permutations of the three directions), and
record degeneracy and the cube-class (Kummer) data of every family.

Run:  .venv/bin/python general/scripts/cube_lines.py     (exact; about a minute)
Writes general/data/cube_lines.json.
"""
import itertools
import json
import os
import random
import sys
from fractions import Fraction

import sympy as sp

ROWS = (0, 1, 2)
COLS = (3, 4, 5)
CELLS = [(r, 3 + s) for r in range(3) for s in range(3)]  # cell index 3r+s
DELTA = {1: (1, 0), 2: (0, 1), 3: (1, 1)}


def constraints(col):
    """Linear equations on the 12 unknowns (alpha_0..5, beta_0..5) for colouring col."""
    rows = []
    for (r, s), c in zip(CELLS, col):
        if c == 0:  # w_r = w_s
            e = [0] * 12; e[r] = 1; e[s] = -1; rows.append(e)
            e = [0] * 12; e[6 + r] = 1; e[6 + s] = -1; rows.append(e)
        elif c == 1:  # direction (1,0): beta_r = beta_s
            e = [0] * 12; e[6 + r] = 1; e[6 + s] = -1; rows.append(e)
        elif c == 2:  # direction (0,1): alpha_r = alpha_s
            e = [0] * 12; e[r] = 1; e[s] = -1; rows.append(e)
        else:  # direction (1,1): alpha_r - beta_r = alpha_s - beta_s
            e = [0] * 12; e[r] = 1; e[6 + r] = -1; e[s] = -1; e[6 + s] = 1; rows.append(e)
    return rows


def nullspace(rows):
    M = sp.Matrix(rows) if rows else sp.zeros(0, 12)
    return [list(v) for v in M.nullspace()]


def vec(w, v):
    return (w[v], w[6 + v])


def ident_zero(basis, f):
    """f: function of a solution vector returning a number; True if zero on every basis vector."""
    return all(f(b) == 0 for b in basis)


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def analyse(col):
    """Return None if col is not realised exactly by the generic member, else a record."""
    basis = nullspace(constraints(col))
    used = sorted(set(c for c in col if c))
    if len(used) < 2:
        return None
    # exactness: every coloured cell has a non-zero vector on the generic member
    for (r, s), c in zip(CELLS, col):
        if c == 0:
            continue
        if ident_zero(basis, lambda w: vec(w, r)[0] - vec(w, s)[0]) and \
           ident_zero(basis, lambda w: vec(w, r)[1] - vec(w, s)[1]):
            return None
    # the six points must span the plane affinely (otherwise U is not 3-dimensional)
    rng = random.Random(12345)
    spans = False
    for _ in range(3):
        coeffs = [rng.randint(-10**6, 10**6) for _ in basis]
        w = [sum(cf * b[i] for cf, b in zip(coeffs, basis)) for i in range(12)]
        pts = [vec(w, v) for v in range(6)]
        d = [(p[0] - pts[0][0], p[1] - pts[0][1]) for p in pts[1:]]
        if any(cross(d[i], d[j]) != 0 for i in range(5) for j in range(i + 1, 5)):
            spans = True
            break
    if not spans:
        return None
    dimS = len(basis)
    stab = 1 if len(used) == 3 else 2
    fam_dim = dimS - 2 - stab
    # degeneracy (identities on the whole family)
    degen = []
    for (r, s), c in zip(CELLS, col):
        if c == 0:
            degen.append("zero cell (%d,%d)" % (r, s - 3))
    for a, b in itertools.combinations(ROWS, 2):
        if ident_zero(basis, lambda w: vec(w, a)[0] - vec(w, b)[0]) and \
           ident_zero(basis, lambda w: vec(w, a)[1] - vec(w, b)[1]):
            degen.append("rows %d,%d equal (P_%d = P_%d)" % (a, b, a, b))
    for a, b in itertools.combinations(COLS, 2):
        if ident_zero(basis, lambda w: vec(w, a)[0] - vec(w, b)[0]) and \
           ident_zero(basis, lambda w: vec(w, a)[1] - vec(w, b)[1]):
            degen.append("columns %d,%d equal" % (a - 3, b - 3))
    for (r, s), (r2, s2) in itertools.combinations(CELLS, 2):
        if r == r2 or s == s2:
            continue
        f0 = lambda w: vec(w, r)[0] - vec(w, s)[0] - vec(w, r2)[0] + vec(w, s2)[0]
        f1 = lambda w: vec(w, r)[1] - vec(w, s)[1] - vec(w, r2)[1] + vec(w, s2)[1]
        if ident_zero(basis, f0) and ident_zero(basis, f1):
            degen.append("M(%d,%d) = M(%d,%d)" % (r, s - 3, r2, s2 - 3))
    return dict(col=list(col), B=len(used), dimS=dimS, family_dim=fam_dim,
                degenerate=degen, basis=[[str(x) for x in b] for b in basis])


def symmetries():
    """Aut(K_{3,3}) on vertices (72 elements) combined with permutations of colours 1,2,3."""
    vperms = []
    for pr in itertools.permutations(range(3)):
        for pc in itertools.permutations(range(3)):
            p = list(pr) + [3 + x for x in pc]
            vperms.append(p)
            q = [3 + pr[0], 3 + pr[1], 3 + pr[2], pc[0], pc[1], pc[2]]  # swap sides
            vperms.append(q)
    cell_index = {(r, s): 3 * r + (s - 3) for r, s in CELLS}
    cellperms = []
    for p in vperms:
        perm = []
        for r, s in CELLS:
            a, b = p[r], p[s]
            if a >= 3:  # swapped sides: edge (b, a) with b a row
                a, b = b, a
            perm.append(cell_index[(a, b)])
        cellperms.append(perm)
    colperms = [{0: 0, 1: cp[0], 2: cp[1], 3: cp[2]} for cp in itertools.permutations((1, 2, 3))]
    return cellperms, colperms


def canon(col, cellperms, colperms):
    best = None
    for cp in cellperms:
        moved = [0] * 9
        for i, j in enumerate(cp):
            moved[j] = col[i]
        for kp in colperms:
            t = tuple(kp[x] for x in moved)
            if best is None or t < best:
                best = t
    return best


def main():
    cellperms, colperms = symmetries()
    assert len(cellperms) == 72
    seen = {}
    count_real = 0
    for col in itertools.product(range(4), repeat=9):
        used = set(col) - {0}
        if len(used) < 2:
            continue
        # quick pre-filter: colours must be "canonical" up to colour permutation (first-occurrence order)
        order = [c for c in col if c]
        firsts = []
        for c in order:
            if c not in firsts:
                firsts.append(c)
        if firsts != sorted(firsts) or firsts[0] != 1:
            continue
        key = canon(col, cellperms, colperms)
        if key in seen:
            continue
        rec = analyse(key)
        seen[key] = rec
        if rec is not None:
            count_real += 1
    fams = [r for r in seen.values() if r is not None]
    fams.sort(key=lambda r: (r["B"], len(r["degenerate"]) > 0, -r["family_dim"], r["col"]))
    out = dict(description="Orbits of lines in P^4 with B <= 3 for the K33 arrangement",
               orbits=fams)
    path = os.path.join(os.path.dirname(__file__), "..", "data", "cube_lines.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("realisable orbits:", len(fams))
    for r in fams:
        grid = "/".join("".join(str(c) for c in r["col"][3 * i:3 * i + 3]) for i in range(3))
        nd = "NON-DEGENERATE" if not r["degenerate"] else "degenerate: " + "; ".join(r["degenerate"][:3]) + (" ..." if len(r["degenerate"]) > 3 else "")
        print("B=%d genus=%d famdim=%d colouring %s  %s" % (r["B"], 0 if r["B"] == 2 else 1, r["family_dim"], grid, nd))


if __name__ == "__main__":
    main()
