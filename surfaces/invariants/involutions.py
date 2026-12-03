"""Involutions of the k-line sub-arrangements (k = 7, 8) and their fixed lines.

Every projective involution of P^2 is a harmonic homology: it fixes a line Lambda pointwise
and an isolated point O (its centre).  A lift to X_A of an element of Aut(arr A) can fix
a curve pointwise only over Lambda (or over E_O when O is a blown-up triple point).  For
the quotient argument of PART2.md section 3 we need n(Lambda, A), the number of distinct
points in which the other lines of A meet Lambda.

  python surfaces/invariants/involutions.py
"""
import json
import os
from fractions import Fraction

import sympy as sp

from arrangement import form, normalize, cross
from configurations import equivalences
from lines import analyse, describe_line

HERE = os.path.dirname(os.path.abspath(__file__))


def point_matrix(A, sigma):
    """A 3x3 matrix N acting on points (m, S, D) with l_{sigma(c)}(N P) proportional to l_c(P)."""
    # dual matrix M with M v_c ~ v_sigma(c): solve from a frame, then N = (M^-1)^T up to scalar
    cells = list(sigma)
    rows = []
    unknowns = sp.symbols("a0:9")
    Msym = sp.Matrix(3, 3, unknowns)
    lam = sp.symbols("l0:%d" % len(cells))
    eqs = []
    for n, c in enumerate(cells):
        v = sp.Matrix(form(c))
        w = sp.Matrix(form(sigma[c]))
        eqs += list(Msym * v - lam[n] * w)
    sol = sp.solve(eqs + [lam[0] - 1], list(unknowns) + list(lam), dict=True)
    assert sol, "no matrix"
    M = Msym.subs(sol[0])
    N = (M.inv()).T
    return N


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    out = {}
    for c in cfg["configurations"]:
        if c["k"] not in (7, 8):
            continue
        A = [tuple(x) for x in c["cells"]]
        rows = []
        for sigma, nu in equivalences(A, A):
            if all(sigma[x] == x for x in A):
                continue
            N = point_matrix(A, sigma)
            if not (N * N).applyfunc(sp.nsimplify).is_diagonal() or len(set((N * N).diagonal())) != 1:
                continue  # not an involution
            ev = N.eigenvects()
            fixed_line = None
            centre = None
            for val, mult, vecs in ev:
                if len(vecs) == 2:
                    # Lambda = span of the two eigenvectors -> its line coordinates
                    L = normalize(cross(tuple(vecs[0]), tuple(vecs[1])))
                    fixed_line = L
                elif len(vecs) == 1:
                    centre = normalize(tuple(vecs[0]))
            assert fixed_line is not None
            r = analyse(fixed_line, A)
            perm = sorted((list(x), list(sigma[x])) for x in A if sigma[x] != x)
            rows.append({"swapped_cells": perm, "fixed_line": list(fixed_line),
                         "equation": describe_line(fixed_line), "centre": list(centre),
                         "n": r["n"], "branch": r["branch"], "genus_over_line": r["genus"],
                         "components_over_line": r["components"],
                         "twist_classes": sorted({str(v) for v in nu.values()})})
        out[c["name"]] = rows
        for r in rows:
            print("%s: involution fixing line %-12s n=%d (genus of lift %d, %d components, branch=%s), centre %s" % (
                c["name"], r["equation"], r["n"], r["genus_over_line"], r["components_over_line"],
                r["branch"], r["centre"]))
    json.dump(out, open(os.path.join(HERE, "involutions.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
