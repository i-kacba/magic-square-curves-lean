"""Smooth conics in the base P^4 of the semi-magic cube fourfold with lifts of genus <= 1.

A smooth conic C meets a cell hyperplane not containing its plane in two points (or one tangent
point); the vanishing order is 1 or 2, never divisible by 3.  So every such point is a branch point
(general/FRAMEWORK.md, Theorem 2.1), and by Corollary 2.2 a lift of genus <= 1 needs B <= 3: all the
intersections of C with the arrangement lie in at most three points of C.  Conversely B = 2 gives
genus 0 and B = 3 gives genus 1, whatever W is (|W| = 3 or 9).

Model (as in cube_lines.py): the plane of C is a 4-dimensional U in F^6 containing (1,...,1); a basis
(1, e_X, e_Y, e_Z) attaches to every vertex v of K_{3,3} a point w_v in F^3, up to translation; on the
plane the cell form of (r, s) is the functional w_r - w_s.  Put C in Veronese form (t^2 : tu : u^2)
with its special points at t/u = 0, infinity, 1.  A functional lam restricts to the binary quadratic
lam0 t^2 + lam1 tu + lam2 u^2, whose roots lie in {0, 1, infinity} iff lam is proportional to one of
  1: tu, 2: t(t-u), 3: u(t-u) (two simple zeros), 4: t^2, 5: u^2, 6: (t-u)^2 (one double zero).
So a conic with B <= 3 is a colouring of the nine cells by {0 (zero cell), 1..6 (type)} together with
points w_v satisfying w_r - w_s parallel to the type vector.  We enumerate colourings by depth-first
search with exact pruning modulo a large prime, keep those realised exactly by the generic member with
the six points spanning F^3 affinely, reduce modulo the symmetries (72 grid symmetries x S_3 on the
special points), and re-verify every representative over Q with sympy.

Run:  .venv/bin/python general/scripts/cube_conics.py     (writes general/data/cube_conics.json)
"""
import itertools
import json
import os
import random
import sys

import sympy as sp

PR = 2_147_483_647  # prime for the fast search; representatives are re-verified over Q

# binary quadratic forms with roots in {0, 1, inf}; functional (l0, l1, l2) <-> l0 t^2 + l1 tu + l2 u^2
TYPES = {
    1: ((0, 1, 0), "tu", (0, "inf")),            # simple zeros at t = 0 and t = inf
    2: ((1, -1, 0), "t(t-u)", (0, 1)),
    3: ((0, 1, -1), "u(t-u)", (1, "inf")),
    4: ((1, 0, 0), "t^2", (0, 0)),                # double zero at t = 0
    5: ((0, 0, 1), "u^2", ("inf", "inf")),        # double zero at u = 0, i.e. t = inf
    6: ((1, -2, 1), "(t-u)^2", (1, 1)),
}
CELLS = [(r, 3 + s) for r in range(3) for s in range(3)]
# unknowns: w_v in F^3 for v in (0,1,2,3(s0),4,5); translation fixed by w_3 = 0 -> unknowns for v != 3
VARS = [0, 1, 2, 4, 5]


def var_index(v, i):
    return 3 * VARS.index(v) + i


def perp_basis(delta):
    # two independent vectors orthogonal (dot product) to delta
    cands = [(delta[1], -delta[0], 0), (delta[2], 0, -delta[0]), (0, delta[2], -delta[1])]
    out = []
    for c in cands:
        if any(c):
            trial = out + [c]
            if sp.Matrix(trial).rank() == len(trial):
                out.append(c)
        if len(out) == 2:
            break
    return out


PERP = {k: perp_basis(TYPES[k][0]) for k in TYPES}


def rows_for(cell, col):
    r, s = cell
    rows = []
    def diff_row(coeffs):
        e = [0] * 15
        for i in range(3):
            if r != 3:
                e[var_index(r, i)] += coeffs[i]
            if s != 3:
                e[var_index(s, i)] -= coeffs[i]
        return e
    if col == 0:
        for i in range(3):
            c = [0, 0, 0]; c[i] = 1
            rows.append(diff_row(c))
    else:
        for n in PERP[col]:
            rows.append(diff_row(n))
    return rows


EXACT = "--exact" in sys.argv


def nullspace_mod(rows, ncols=15, p=PR):
    if EXACT:
        return nullspace_q(rows, ncols)
    M = [list(x % p for x in row) for row in rows]
    piv = []
    rr = 0
    for c in range(ncols):
        pr = None
        for i in range(rr, len(M)):
            if M[i][c]:
                pr = i; break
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
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-M[i][f]) % p
        basis.append(v)
    return basis


def nullspace_q(rows, ncols=15):
    from fractions import Fraction as Fr
    M = [[Fr(x) for x in row] for row in rows]
    piv = []
    rr = 0
    for c in range(ncols):
        pr = None
        for i in range(rr, len(M)):
            if M[i][c] != 0:
                pr = i; break
        if pr is None:
            continue
        M[rr], M[pr] = M[pr], M[rr]
        inv = 1 / M[rr][c]
        M[rr] = [x * inv for x in M[rr]]
        for i in range(len(M)):
            if i != rr and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[rr])]
        piv.append(c)
        rr += 1
        if rr == len(M):
            break
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * ncols
        v[f] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -M[i][f]
        basis.append(v)
    return basis


def diff_vec(sol, cell):
    r, s = cell
    out = []
    for i in range(3):
        a = sol[var_index(r, i)] if r != 3 else 0
        b = sol[var_index(s, i)] if s != 3 else 0
        out.append(a - b)
    return out


def exact_ok(basis, assigned):
    """every assigned non-zero colour has a vector not identically zero on the solution space"""
    for cell, col in assigned:
        if col == 0:
            continue
        if EXACT:
            if all(all(x == 0 for x in diff_vec(b, cell)) for b in basis):
                return False
        elif all(all(x % PR == 0 for x in diff_vec(b, cell)) for b in basis):
            return False
    return True


def spans(basis, p=PR):
    if EXACT:
        rng = random.Random(7)
        for _ in range(3):
            coeffs = [rng.randint(-10**6, 10**6) for _ in basis]
            sol = [sum(c * b[i] for c, b in zip(coeffs, basis)) for i in range(15)]
            pts = [[0, 0, 0] if v == 3 else [sol[var_index(v, i)] for i in range(3)] for v in range(6)]
            M = sp.Matrix([[sp.Rational(pts[v][i]) - pts[3][i] for i in range(3)] for v in range(6) if v != 3])
            if M.rank() == 3:
                return True
        # deterministic fallback: symbolic generic member
        tt = sp.symbols("q0:%d" % len(basis))
        sol = [sum(tt[j] * sp.Rational(basis[j][i]) for j in range(len(basis))) for i in range(15)]
        pts = [[0, 0, 0] if v == 3 else [sol[var_index(v, i)] for i in range(3)] for v in range(6)]
        return sp.Matrix([pts[v] for v in range(6) if v != 3]).rank() == 3
    rng = random.Random(7)
    for _ in range(3):
        coeffs = [rng.randrange(1, p) for _ in basis]
        sol = [sum(c * b[i] for c, b in zip(coeffs, basis)) % p for i in range(15)]
        pts = [[0, 0, 0] if v == 3 else [sol[var_index(v, i)] for i in range(3)] for v in range(6)]
        M = sp.Matrix([[(pts[v][i] - pts[3][i]) for i in range(3)] for v in range(6) if v != 3])
        # rank mod p
        Mp = [[int(x) % p for x in row] for row in M.tolist()]
        if rank_mod(Mp, p) == 3:
            return True
    return False


def rank_mod(M, p=PR):
    M = [row[:] for row in M]
    r = 0
    ncols = len(M[0]) if M else 0
    for c in range(ncols):
        pr = None
        for i in range(r, len(M)):
            if M[i][c] % p:
                pr = i; break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r


ORDER = [0, 3, 6, 1, 4, 7, 2, 5, 8]  # cell indices: column s0 first, then s1, s2


def search():
    found = []
    nodes = [0]

    def rec(depth, assigned, rows):
        nodes[0] += 1
        if depth == 9:
            basis = nullspace_mod(rows)
            if exact_ok(basis, assigned) and spans(basis):
                col = [None] * 9
                for cell, c in assigned:
                    col[CELLS.index(cell)] = c
                found.append(tuple(col))
            return
        cell = CELLS[ORDER[depth]]
        for c in range(7):
            new_rows = rows + rows_for(cell, c)
            new_assigned = assigned + [(cell, c)]
            basis = nullspace_mod(new_rows)
            if not exact_ok(basis, new_assigned):
                continue
            rec(depth + 1, new_assigned, new_rows)

    rec(0, [], [])
    return found, nodes[0]


# symmetries: grid symmetries (72) on cells, and S_3 on the special points {0, 1, inf} acting on types
def grid_perms():
    cell_index = {(r, s): 3 * r + (s - 3) for r, s in CELLS}
    out = []
    for pr in itertools.permutations(range(3)):
        for pc in itertools.permutations(range(3)):
            for swap in (False, True):
                perm = []
                for r, s in CELLS:
                    a, b = pr[r], pc[s - 3]
                    if swap:
                        a, b = b, a
                    perm.append(cell_index[(a, 3 + b)])
                out.append(perm)
    return out


def type_perms():
    # a type is determined by its root multiset in {0, 1, inf}
    roots = {k: tuple(sorted(map(str, TYPES[k][2]))) for k in TYPES}
    inv = {v: k for k, v in roots.items()}
    out = []
    pts = ["0", "1", "inf"]
    for p in itertools.permutations(pts):
        m = dict(zip(pts, p))
        perm = {0: 0}
        for k in TYPES:
            perm[k] = inv[tuple(sorted(m[x] for x in roots[k]))]
        out.append(perm)
    return out


def canon(col, gps, tps):
    best = None
    for g in gps:
        moved = [0] * 9
        for i, j in enumerate(g):
            moved[j] = col[i]
        for t in tps:
            c = tuple(t[x] for x in moved)
            if best is None or c < best:
                best = c
    return best


def verify_exact(col):
    """Re-derive the family over Q: solution space, exactness, spanning, degeneracy, B."""
    rows = []
    for cell, c in zip(CELLS, col):
        rows += rows_for(cell, c)
    M = sp.Matrix(rows)
    basis = [list(v) for v in M.nullspace()]
    for cell, c in zip(CELLS, col):
        if c and all(all(x == 0 for x in diff_vec(b, cell)) for b in basis):
            return None
    t = sp.symbols("p0:%d" % len(basis))
    gen = [sum(t[j] * basis[j][i] for j in range(len(basis))) for i in range(15)]
    pts = [[0, 0, 0] if v == 3 else [gen[var_index(v, i)] for i in range(3)] for v in range(6)]
    Mpts = sp.Matrix([pts[v] for v in range(6) if v != 3])
    if Mpts.rank() < 3:
        return None
    special = set()
    for c in col:
        if c:
            special.update(map(str, TYPES[c][2]))
    B = len(special)
    degen = [("zero cell (%d,%d)" % (r, s - 3)) for (r, s), c in zip(CELLS, col) if c == 0]
    vec = lambda v: sp.Matrix(pts[v])
    for a, b in itertools.combinations(range(3), 2):
        if (vec(a) - vec(b)).is_zero_matrix:
            degen.append("rows %d,%d equal" % (a, b))
    for a, b in itertools.combinations(range(3, 6), 2):
        if (vec(a) - vec(b)).is_zero_matrix:
            degen.append("columns %d,%d equal" % (a - 3, b - 3))
    for (r, s), (r2, s2) in itertools.combinations(CELLS, 2):
        if r != r2 and s != s2 and (vec(r) - vec(s) - vec(r2) + vec(s2)).is_zero_matrix:
            degen.append("M(%d,%d) = M(%d,%d)" % (r, s - 3, r2, s2 - 3))
    # zero magic sum: the transversal sum restricted to the plane
    trans = vec(0) - vec(3) + vec(1) - vec(4) + vec(2) - vec(5)
    zero_sum = trans.is_zero_matrix
    # translations are already fixed (w_{s0} = 0); the Veronese conic with its special points at
    # 0, 1, inf has stabiliser = scalars (B = 3) or scalars x a torus (B = 2)
    famdim = len(basis) - 1 - (0 if B == 3 else 1)
    # restricted cell functionals (as forms in t,u on C) for the record
    T, Uu = sp.symbols("t u")
    forms = []
    for (r, s) in CELLS:
        lam = vec(r) - vec(s)
        forms.append(str(sp.factor(lam[0] * T**2 + lam[1] * T * Uu + lam[2] * Uu**2)))
    return dict(col=list(col), B=B, genus=0 if B == 2 else 1, family_dim=famdim,
                degenerate=degen, zero_magic_sum=bool(zero_sum), forms=forms,
                params=[str(x) for x in t])


def main():
    found, nodes = search()
    print("mode:", "exact over Q" if EXACT else "modulo %d" % PR)
    print("search nodes:", nodes, " exact colourings:", len(found))
    gps, tps = grid_perms(), type_perms()
    reps = {}
    for col in found:
        key = canon(col, gps, tps)
        reps.setdefault(key, 0)
        reps[key] += 1
    print("orbits:", len(reps))
    records = []
    for key in sorted(reps):
        rec = verify_exact(key)
        if rec is None:
            print("WARNING: representative failed exact verification", key)
            continue
        records.append(rec)
    records.sort(key=lambda r: (len(r["degenerate"]) > 0, r["zero_magic_sum"] is False, r["B"], -r["family_dim"]))
    nondeg = [r for r in records if not r["degenerate"]]
    print("verified orbits:", len(records), " non-degenerate:", len(nondeg))
    for r in nondeg:
        print("B=%d genus=%d famdim=%d zero_sum=%s col=%s" % (r["B"], r["genus"], r["family_dim"], r["zero_magic_sum"], r["col"]))
        print("    forms:", r["forms"])
    out = dict(description="Orbits of smooth conics in P^4 meeting the K33 arrangement in <= 3 points",
               types={k: TYPES[k][1] for k in TYPES}, orbits=records)
    path = os.path.join(os.path.dirname(__file__), "..", "data", "cube_conics.json")
    json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
