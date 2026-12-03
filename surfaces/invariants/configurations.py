"""Symmetries of the nine-line arrangement, orbits of k-subsets, named configurations.

Writes configurations.json (read by the other tracks) and prints a summary.

  python surfaces/invariants/configurations.py

Exact arithmetic throughout (Fractions).  Running time: a few seconds.
"""
import json
import os
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd

from arrangement import (CELLS, BOARD, CELL_TO_BOARD, form, det3, dihedral_group, act,
                         subarrangement, board_picture, grid_lines, intersection_points)

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------
# linear algebra over Q


def mat_inv3(V):
    a = [[Fraction(x) for x in row] for row in V]
    n = 3
    aug = [row + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    for col in range(n):
        piv = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        aug[col] = [x / p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def matvec(M, v):
    return [sum(M[i][k] * v[k] for k in range(3)) for i in range(3)]


def cols(vs):
    return [[vs[j][i] for j in range(3)] for i in range(3)]


def proportional(u, w):
    """If u = nu * w with nu != 0, return nu, else None."""
    nu = None
    for a, b in zip(u, w):
        if b == 0:
            if a != 0:
                return None
            continue
        r = Fraction(a) / Fraction(b)
        if nu is None:
            nu = r
        elif nu != r:
            return None
    if nu is None or nu == 0:
        return None
    return nu


def squarefree_class(q):
    """Squarefree integer d with q = d * (rational square)."""
    q = Fraction(q)
    n = q.numerator * q.denominator
    sign = -1 if n < 0 else 1
    n = abs(n)
    d = 1
    p = 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e % 2:
            d *= p
        p += 1
    d *= n
    return sign * d


# ----------------------------------------------------------------------------
# projective equivalences between sub-arrangements

def general_quadruples(A):
    """Ordered 4-tuples of cells of A whose lines have no 3 concurrent."""
    out = []
    for q in permutations(A, 4):
        ok = all(det3(form(a), form(b), form(c)) != 0 for a, b, c in combinations(q, 3))
        if ok:
            out.append(q)
    return out


def equivalences(A, B):
    """All bijections sigma: A -> B induced by a projective map of the plane.

    Returns a list of (sigma, nu) where sigma is a dict and nu a dict c -> Fraction
    with  M v_c = nu_c * v_{sigma(c)}  for the dual matrix M (normalised so that
    nu = 1 on the first frame line).  The induced isomorphism X_A -> X_B is defined
    over Q(sqrt(nu_c / nu_c')) ; it is defined over Q iff all nu_c lie in one
    square class.
    """
    A = sorted(A)
    B = sorted(B)
    if len(A) != len(B):
        return []
    quadsA = general_quadruples(A)
    if not quadsA:
        raise ValueError("A has no frame")
    frame = quadsA[0]
    res = []
    seen = set()
    V = [form(c) for c in frame]
    Vinv = mat_inv3(cols(V[:3]))
    a = matvec(Vinv, V[3])  # v4 = sum a_i v_i
    if any(x == 0 for x in a):
        raise ValueError("bad frame")
    for q in general_quadruples(B):
        W = [form(c) for c in q]
        Winv = mat_inv3(cols(W[:3]))
        b = matvec(Winv, W[3])
        if any(x == 0 for x in b):
            continue
        nu = [b[i] / a[i] for i in range(3)]
        # M = W diag(nu) V^-1
        Wd = [[Fraction(W[j][i]) * nu[j] for j in range(3)] for i in range(3)]
        M = matmul(Wd, Vinv)
        sigma = {}
        nus = {}
        ok = True
        used = set()
        for c in A:
            u = matvec(M, form(c))
            hit = None
            for d in B:
                if d in used:
                    continue
                r = proportional(u, form(d))
                if r is not None:
                    hit = (d, r)
                    break
            if hit is None:
                ok = False
                break
            sigma[c] = hit[0]
            nus[c] = hit[1]
            used.add(hit[0])
        if not ok:
            continue
        key = tuple(sigma[c] for c in A)
        if key in seen:
            continue
        seen.add(key)
        res.append((sigma, nus))
    return res


def twist_classes(nus):
    """Tuple of squarefree classes of nu_c / nu_{c0} (c in sorted order)."""
    cs = sorted(nus)
    base = nus[cs[0]]
    return tuple(squarefree_class(nus[c] / base) for c in cs)


# ----------------------------------------------------------------------------
# dihedral group: names

def describe(g):
    """Board meaning of the symmetry g (2x2 matrix acting on (i, j))."""
    perm = {}
    for pos, c in BOARD.items():
        perm[pos] = CELL_TO_BOARD[act(g, c)]
    cands = {
        "identity": lambda r, c: (r, c),
        "rotation 90 clockwise": lambda r, c: (c, 2 - r),
        "rotation 180": lambda r, c: (2 - r, 2 - c),
        "rotation 270 clockwise": lambda r, c: (2 - c, r),
        "transpose (main diagonal)": lambda r, c: (c, r),
        "anti-transpose": lambda r, c: (2 - c, 2 - r),
        "left-right mirror": lambda r, c: (r, 2 - c),
        "up-down mirror": lambda r, c: (2 - r, c),
    }
    for name, f in cands.items():
        if all(perm[pos] == f(*pos) for pos in BOARD):
            return name
    raise ValueError("not a board symmetry")


def ij_formula(g):
    def term(a, b):
        parts = []
        for coef, var in ((a, "i"), (b, "j")):
            if coef == 1:
                parts.append(var)
            elif coef == -1:
                parts.append("-" + var)
        return "+".join(parts).replace("+-", "-")
    return "(i,j)->(%s,%s)" % (term(*g[0]), term(*g[1]))


# ----------------------------------------------------------------------------

def orbits(k, G):
    seen = set()
    orbs = []
    for A in combinations(CELLS, k):
        A = tuple(sorted(A))
        if A in seen:
            continue
        orb = set()
        for g in G:
            orb.add(tuple(sorted(act(g, c) for c in A)))
        seen |= orb
        orbs.append(sorted(orb))
    return orbs


def rep_key(A):
    """Representative choice: the orbit element whose released set (complement), as a
    sorted list of indices into CELLS, is lexicographically smallest."""
    rel = sorted(CELLS.index(c) for c in CELLS if c not in A)
    return rel


def main():
    G = dihedral_group()
    assert len(G) == 8
    # 1. projective automorphisms of the full arrangement
    full = equivalences(CELLS, CELLS)
    for sigma, nus in full:
        # each must come from the dihedral group, with nu all equal
        assert any(all(act(g, c) == sigma[c] for c in CELLS) for g in G)
    print("projective automorphisms of the nine-line arrangement:", len(full))

    counts = {k: len(orbits(k, G)) for k in range(10)}
    print("D4-orbits on k-subsets, k=0..9:", counts)

    bremner_A = tuple(sorted(c for c in CELLS if c not in [(-1, 0), (-1, 1)]))

    configs = []
    for k in (6, 7, 8, 9):
        orbs = orbits(k, G)
        data = []
        for orb in orbs:
            rep = min(orb, key=rep_key)
            sub = subarrangement(rep)
            t3 = sub["t"].get(3, 0)
            data.append((-t3, rep_key(rep), rep, orb, sub))
        data.sort(key=lambda x: (x[0], x[1]))
        for idx, (_, _, rep, orb, sub) in enumerate(data):
            name = "%d%s" % (k, "abcdefghijklmnop"[idx])
            stab = [g for g in G if tuple(sorted(act(g, c) for c in rep)) == tuple(rep)]
            t2 = sub["t"].get(2, 0)
            t3 = sub["t"].get(3, 0)
            assert set(sub["t"]) <= {2, 3}
            triples = sorted([list(map(list, cs)) for P, cs in sub["points"].items() if len(cs) == 3])
            tp = sorted([[list(P), list(map(list, cs))] for P, cs in sub["points"].items() if len(cs) == 3])
            dp = sorted([[list(P), list(map(list, cs))] for P, cs in sub["points"].items() if len(cs) == 2])
            configs.append({
                "name": name,
                "k": k,
                "cells": [list(c) for c in rep],
                "released": [list(c) for c in CELLS if c not in rep],
                "board": board_picture(rep),
                "orbit_size": len(orb),
                "orbit": [[list(c) for c in A] for A in orb],
                "stabiliser": [describe(g) for g in stab],
                "stabiliser_ij": [ij_formula(g) for g in stab],
                "t2": t2,
                "t3": t3,
                "nodes": t3 * 2 ** (k - 4),
                "triple_points": [{"point": P, "cells": cs} for P, cs in tp],
                "double_points": [{"point": P, "cells": cs} for P, cs in dp],
                "is_bremner_configuration": tuple(bremner_A) in [tuple(A) for A in orb],
            })

    # 2. sub-arrangement equivalences (automorphisms and coincidences)
    byname = {c["name"]: c for c in configs}
    for c in configs:
        A = [tuple(x) for x in c["cells"]]
        auts = equivalences(A, A)
        over_q = [s for s, nu in auts if len(set(twist_classes(nu))) == 1]
        classes = sorted({tuple(sorted(set(twist_classes(nu)))) for s, nu in auts})
        c["aut_arrangement_order"] = len(auts)
        c["aut_arrangement_twist_free_order"] = len(over_q)
        c["aut_arrangement_twist_square_classes"] = [list(x) for x in classes]
        # X_A automorphisms (k >= 7): extension of Aut(arrangement) by (Z/2)^(k-1)
        if c["k"] >= 7:
            c["aut_X_order_over_Qbar"] = len(auts) * 2 ** (c["k"] - 1)
    coincidences = []
    for k in (6, 7, 8, 9):
        names = [c["name"] for c in configs if c["k"] == k]
        for n1, n2 in combinations(names, 2):
            A = [tuple(x) for x in byname[n1]["cells"]]
            B = [tuple(x) for x in byname[n2]["cells"]]
            eq = equivalences(A, B)
            if eq:
                classes = sorted({tuple(sorted(set(twist_classes(nu)))) for s, nu in eq})
                twist_free = any(len(set(twist_classes(nu))) == 1 for s, nu in eq)
                sigma, nu = eq[0]
                coincidences.append({
                    "configurations": [n1, n2],
                    "number_of_equivalences": len(eq),
                    "isomorphic_over_Q": twist_free,
                    "square_classes_of_nu_ratios": [list(x) for x in classes],
                    "example_sigma": [[list(a), list(sigma[a])] for a in sorted(sigma)],
                    "example_nu": [[list(a), str(nu[a])] for a in sorted(nu)],
                })
    out = {
        "description": "Named orbit representatives of k-subsets of cells (k = 6..9) under the 8 board "
                       "symmetries, with the combinatorics of each sub-arrangement. Generated by "
                       "surfaces/invariants/configurations.py.",
        "convention": {
            "plane_coordinates": "(m : S : D)",
            "cell_form": "cell (i, j) carries l = m + i*S + j*D",
            "board_layout_rows": [[list(BOARD[(r, cc)]) for cc in range(3)] for r in range(3)],
            "board_picture": "rows top to bottom separated by '/', 'S' = cell required square",
            "naming_rule": "within each k, orbits sorted by number of triple points (descending), "
                           "then by the lexicographically smallest released set (indices into "
                           "cells_order); letters a, b, ... in that order",
            "cells_order": [list(c) for c in CELLS],
            "representative_rule": "the orbit element whose released set, as sorted indices into "
                                   "cells_order, is lexicographically smallest",
        },
        "symmetry_group": [{"ij": ij_formula(g), "board": describe(g), "matrix": [list(r) for r in g]} for g in G],
        "projective_automorphisms_of_arrangement": len(full),
        "orbit_counts": counts,
        "bremner_square": {"m": 180625, "S": -41496, "D": 138600,
                           "non_square_cells": [[-1, 0], [-1, 1]]},
        "configurations": configs,
        "coincidences": coincidences,
    }
    with open(os.path.join(HERE, "configurations.json"), "w") as f:
        json.dump(out, f, indent=1)
    for c in configs:
        print("%-4s k=%d board=%s released=%s t2=%2d t3=%d nodes=%3d orbit=%d stab=%d |Aut(arr)|=%d (twist-free %d) %s" % (
            c["name"], c["k"], c["board"], c["released"], c["t2"], c["t3"], c["nodes"], c["orbit_size"],
            len(c["stabiliser"]), c["aut_arrangement_order"], c["aut_arrangement_twist_free_order"],
            "BREMNER" if c["is_bremner_configuration"] else ""))
    print("coincidences (projectively equivalent sub-arrangements in different orbits):")
    for co in coincidences:
        print("  ", co["configurations"], "equivalences:", co["number_of_equivalences"],
              "over Q:", co["isomorphic_over_Q"], "classes:", co["square_classes_of_nu_ratios"])


if __name__ == "__main__":
    main()
