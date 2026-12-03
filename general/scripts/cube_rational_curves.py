"""Rational curves of degree e = 3, 4 in the base P^4 of the semi-magic cube fourfold whose cell
forms vanish only at three fixed points (general/PART2.md section 3).

A rational curve C -> P^4 of degree e restricts every cell form to a binary form of degree e. By the
genus criterion (FRAMEWORK.md Theorem 2.1, Corollary 2.2 with d = 3) the lift has genus <= 1 only if
the points where some cell vanishes to an order prime to 3 are at most three. This script treats the
case in which ALL zeros of all cell forms lie in three points of P^1, put at t/u = 0, 1, infinity:
every cell form is then a constant times t^a u^b (t - u)^c with a + b + c = e. Cells that vanish to
order 3 at a point outside these three ("free osculating" cells) are NOT covered; see PART2.md.

Model (as for lines and conics): a curve spanning a P^m is a subspace U of F^6 of dimension m + 1
containing (1, ..., 1); a parametrisation attaches to every vertex v of K_{3,3} a vector w_v in F^{e+1}
(coefficients of a binary form of degree e), up to a common translation; the cell form of (r, s) is
w_r - w_s. A colouring assigns to each cell either 0 (identically zero) or a type (a, b, c); the
conditions are linear in the w_v. Depth-first search over colourings with pruning modulo a large prime;
leaves must be realised exactly by the generic member, have no base point, and span at least a plane
with a birational image; orbits modulo grid symmetries and permutations of the three points; every
representative re-derived over Q.

STATUS: written, NOT YET RUN (stopped in the queue when the attack was wound down; see PART2.md,
"State for resumption"). Treat as untested.

Run:  .venv/bin/python general/scripts/cube_rational_curves.py 3     (cubics)
      .venv/bin/python general/scripts/cube_rational_curves.py 4     (quartics)
Writes general/data/cube_rational_curves_e<e>.json.
"""
import itertools
import json
import os
import random
import sys
from fractions import Fraction

import sympy as sp

PR = 2_147_483_647
E = int(sys.argv[1]) if len(sys.argv) > 1 else 3
DIM = E + 1
t, u = sp.symbols("t u")
MONS = [t ** (E - k) * u ** k for k in range(DIM)]


def coeffs(expr):
    P = sp.Poly(sp.expand(expr), t, u)
    return [int(P.coeff_monomial(m)) for m in MONS]


TYPES = {}
for a in range(E + 1):
    for b in range(E + 1 - a):
        c = E - a - b
        TYPES[len(TYPES) + 1] = ((a, b, c), coeffs(t ** a * u ** b * (t - u) ** c))
# multiplicities at the three special points: t = 0 (factor t), t = inf (factor u), t = 1 (factor t-u)
PTS = ("0", "inf", "1")

CELLS = [(r, 3 + s) for r in range(3) for s in range(3)]
VARS = [0, 1, 2, 4, 5]  # w_3 (column 0) is fixed to 0
NV = DIM * len(VARS)


def vi(v, i):
    return DIM * VARS.index(v) + i


def perp(vec):
    M = sp.Matrix([vec])
    return [list(map(int, sp.Matrix(x).applyfunc(lambda y: y * sp.ilcm(*[sp.Rational(z).q for z in x])))) for x in M.nullspace()]


PERP = {k: perp(TYPES[k][1]) for k in TYPES}


def rows_for(cell, col):
    r, s = cell
    out = []
    def diff_row(cf):
        e = [0] * NV
        for i in range(DIM):
            if r != 3:
                e[vi(r, i)] += cf[i]
            if s != 3:
                e[vi(s, i)] -= cf[i]
        return e
    if col == 0:
        for i in range(DIM):
            cf = [0] * DIM; cf[i] = 1
            out.append(diff_row(cf))
    else:
        for n in PERP[col]:
            out.append(diff_row(n))
    return out


def nullspace_mod(rows, p=PR):
    M = [list(x % p for x in row) for row in rows]
    piv = []
    rr = 0
    for c in range(NV):
        pr = next((i for i in range(rr, len(M)) if M[i][c]), None)
        if pr is None:
            continue
        M[rr], M[pr] = M[pr], M[rr]
        inv = pow(M[rr][c], p - 2, p)
        M[rr] = [x * inv % p for x in M[rr]]
        for i in range(len(M)):
            if i != rr and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rr])]
        piv.append(c)
        rr += 1
        if rr == len(M):
            break
    basis = []
    for f in [c for c in range(NV) if c not in piv]:
        v = [0] * NV
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-M[i][f]) % p
        basis.append(v)
    return basis


def diff_vec(sol, cell):
    r, s = cell
    return [(sol[vi(r, i)] if r != 3 else 0) - (sol[vi(s, i)] if s != 3 else 0) for i in range(DIM)]


def exact_ok(basis, assigned):
    for cell, col in assigned:
        if col and all(all(x % PR == 0 for x in diff_vec(b, cell)) for b in basis):
            return False
    return True


def rank_mod(M, p=PR):
    M = [[x % p for x in row] for row in M]
    r = 0
    for c in range(len(M[0]) if M else 0):
        pr = next((i for i in range(r, len(M)) if M[i][c]), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r


def span_rank(basis):
    rng = random.Random(11)
    best = 0
    for _ in range(3):
        cf = [rng.randrange(1, PR) for _ in basis]
        sol = [sum(c * b[i] for c, b in zip(cf, basis)) % PR for i in range(NV)]
        pts = [[sol[vi(v, i)] for i in range(DIM)] for v in VARS]
        best = max(best, rank_mod(pts))
    return best


def base_point(col):
    """a special point at which every non-zero cell vanishes"""
    for k, x in enumerate(PTS):
        if all(c == 0 or TYPES[c][0][k] > 0 for c in col):
            return True
    return False


ORDER = [0, 3, 6, 1, 4, 7, 2, 5, 8]


def search():
    found = []
    nodes = [0]
    def rec(depth, assigned, rows):
        nodes[0] += 1
        if depth == 9:
            col = [None] * 9
            for cell, c in assigned:
                col[CELLS.index(cell)] = c
            if base_point(col):
                return
            basis = nullspace_mod(rows)
            if span_rank(basis) >= 3:
                found.append(tuple(col))
            return
        cell = CELLS[ORDER[depth]]
        for c in range(len(TYPES) + 1):
            nr = rows + rows_for(cell, c)
            na = assigned + [(cell, c)]
            if exact_ok(nullspace_mod(nr), na):
                rec(depth + 1, na, nr)
    rec(0, [], [])
    return found, nodes[0]


def grid_perms():
    idx = {(r, s): 3 * r + (s - 3) for r, s in CELLS}
    out = []
    for pr in itertools.permutations(range(3)):
        for pc in itertools.permutations(range(3)):
            for swap in (False, True):
                perm = []
                for r, s in CELLS:
                    a, b = pr[r], pc[s - 3]
                    if swap:
                        a, b = b, a
                    perm.append(idx[(a, 3 + b)])
                out.append(perm)
    return out


def type_perms():
    inv = {TYPES[k][0]: k for k in TYPES}
    out = []
    for p in itertools.permutations(range(3)):
        perm = {0: 0}
        for k in TYPES:
            m = TYPES[k][0]
            newm = [0, 0, 0]
            for i in range(3):
                newm[p[i]] = m[i]
            perm[k] = inv[tuple(newm)]
        out.append(perm)
    return out


def canon(col, gps, tps):
    best = None
    for g in gps:
        moved = [0] * 9
        for i, j in enumerate(g):
            moved[j] = col[i]
        for tp in tps:
            c = tuple(tp[x] for x in moved)
            if best is None or c < best:
                best = c
    return best


def verify(col):
    rows = []
    for cell, c in zip(CELLS, col):
        rows += rows_for(cell, c)
    basis = [list(v) for v in sp.Matrix(rows).nullspace()]
    for cell, c in zip(CELLS, col):
        if c and all(all(x == 0 for x in diff_vec(b, cell)) for b in basis):
            return None
    q = sp.symbols("q0:%d" % len(basis))
    gen = [sum(q[j] * basis[j][i] for j in range(len(basis))) for i in range(NV)]
    pts = {v: sp.Matrix([gen[vi(v, i)] for i in range(DIM)]) for v in VARS}
    pts[3] = sp.zeros(DIM, 1)
    rk = sp.Matrix.hstack(*[pts[v] for v in VARS]).rank()
    if rk < 3:
        return None
    used = set()
    branch = set()
    for c in col:
        if c:
            for k in range(3):
                mult = TYPES[c][0][k]
                if mult:
                    used.add(PTS[k])
                if mult % 3:
                    branch.add(PTS[k])
    B = len(branch)
    genus = {0: 0, 2: 0, 3: 1}.get(B)
    degen = [("zero cell (%d,%d)" % (r, s - 3)) for (r, s), c in zip(CELLS, col) if c == 0]
    for a, b in itertools.combinations(range(3), 2):
        if (pts[a] - pts[b]).is_zero_matrix:
            degen.append("rows %d,%d equal" % (a, b))
    for a, b in itertools.combinations(range(3, 6), 2):
        if (pts[a] - pts[b]).is_zero_matrix:
            degen.append("columns %d,%d equal" % (a - 3, b - 3))
    for (r, s), (r2, s2) in itertools.combinations(CELLS, 2):
        if r != r2 and s != s2 and (pts[r] - pts[s] - pts[r2] + pts[s2]).is_zero_matrix:
            degen.append("M(%d,%d) = M(%d,%d)" % (r, s - 3, r2, s2 - 3))
    zero_sum = (pts[0] - pts[3] + pts[1] - pts[4] + pts[2] - pts[5]).is_zero_matrix
    stab = {3: 0, 2: 1, 1: 2}[len(used)]
    famdim = len(basis) - 1 - stab
    forms = []
    for (r, s) in CELLS:
        lam = pts[r] - pts[s]
        forms.append(str(sp.factor(sum(lam[i] * MONS[i] for i in range(DIM)))))
    return dict(col=list(col), types=[TYPES[c][0] if c else None for c in col], B=B, genus=genus,
                span_rank=int(rk), family_dim=famdim, degenerate=degen, zero_magic_sum=bool(zero_sum),
                forms=forms, params=[str(x) for x in q])


def main():
    found, nodes = search()
    print("degree", E, " search nodes:", nodes, " exact colourings:", len(found), flush=True)
    gps, tps = grid_perms(), type_perms()
    reps = {}
    for col in found:
        reps.setdefault(canon(col, gps, tps), 0)
    print("orbits:", len(reps), flush=True)
    recs = []
    for key in sorted(reps):
        r = verify(key)
        if r is None:
            print("WARNING: representative failed exact verification", key)
            continue
        recs.append(r)
    nd = [r for r in recs if not r["degenerate"]]
    print("verified orbits:", len(recs), " non-degenerate:", len(nd))
    from collections import Counter
    print("by (B, span rank, degenerate):", Counter((r["B"], r["span_rank"], bool(r["degenerate"])) for r in recs))
    for r in nd:
        print("B=%d genus=%s famdim=%d span=%d zero_sum=%s types=%s" % (
            r["B"], r["genus"], r["family_dim"], r["span_rank"], r["zero_magic_sum"], r["types"]))
        print("   forms:", r["forms"])
    path = os.path.join(os.path.dirname(__file__), "..", "data", "cube_rational_curves_e%d.json" % E)
    json.dump(dict(degree=E, nodes=nodes, orbits=recs), open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
