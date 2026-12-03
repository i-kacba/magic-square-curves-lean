"""Curves on X~_A lying over special lines of the plane of magic squares.

Special lines: every line through at least two of the 20 multiple points of the
nine-line arrangement (this includes the 9 cell lines and the two lines S = 0,
D = 0), together with the 8 coincidence lines {l_c = l_d} through (1:0:0).

For a line L and a configuration A the preimage of L in X~_A splits into
isomorphic smooth components; with n = number of distinct points of L met by the
lines of A (other than L itself):
  genus g = 1 + 2^(n-3) (n-4),  C^2 = 2^(n-2) (n-k+2),  K.C = (k/2-3) 2^(n-1),
  degree in P^(k-1) = 2^(n-2),
  number of components 2^(k-n) (L not a line of A) or 2^(k-1-n) (L a line of A).
(Proofs: REPORT.md, section 3.)

Arithmetic: if two lines c, d of A meet L in the same point, then l_c / l_d is a
constant kappa on L, and a rational point of X_A over L with x_c x_d != 0 needs
kappa to be a square.  We record the square classes of all such kappa.

Writes lines.json and prints, per configuration, the curves of genus <= 1.

  python surfaces/invariants/lines.py
"""
import json
import os
from fractions import Fraction
from itertools import combinations

from arrangement import CELLS, form, cross, normalize, evaluate, intersection_points
from configurations import squarefree_class

HERE = os.path.dirname(os.path.abspath(__file__))


def line_through(P, Q):
    return normalize(cross(P, Q))


def on_line(L, P):
    return sum(a * b for a, b in zip(L, P)) == 0


def special_lines():
    pts = intersection_points()
    P0 = (1, 0, 0)
    lines = set()
    for P, Q in combinations(list(pts), 2):
        lines.add(line_through(P, Q))
    for P in pts:
        lines.add(line_through(P0, P))
    out = []
    for L in sorted(lines):
        thru = [P for P in pts if on_line(L, P)]
        cell = [c for c in CELLS if normalize(form(c)) == L]
        coinc = []
        if on_line(L, P0):
            for c, d in combinations(CELLS, 2):
                # l_c - l_d vanishes on L  <=>  L is the coincidence line of c, d
                diff = tuple(a - b for a, b in zip(form(c), form(d)))
                if normalize(diff) == L:
                    coinc.append((c, d))
        out.append({"line": L, "points": thru, "cell_line": cell[0] if cell else None,
                    "coincidence_pairs": coinc, "through_P0": on_line(L, P0)})
    return out


def param(L):
    """Two points spanning L (integer vectors)."""
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    pts = []
    for e in basis:
        v = cross(L, e)
        if any(v):
            pts.append(v)
    P = pts[0]
    for Q in pts[1:]:
        if any(cross(P, Q)):
            return P, Q
    raise ValueError


def restrict(c, L):
    """Linear form l_c restricted to L, as a pair (value at P, value at Q)."""
    P, Q = param(L)
    return (evaluate(c, P), evaluate(c, Q))


def analyse(L, A):
    """Return n, genus, branch flag, kappa square classes for line L and config A."""
    k = len(A)
    branch = [c for c in A if normalize(form(c)) == L]
    others = [c for c in A if c not in branch]
    # group by zero on L: forms on L are (a, b) ~ a*s + b*t ; zero at (-b : a)
    groups = {}
    for c in others:
        a, b = restrict(c, L)
        z = normalize((-b, a, 0))[:2] if (a, b) != (0, 0) else None
        assert z is not None
        groups.setdefault(z, []).append(c)
    n = len(groups)
    kappas = []
    for z, cs in groups.items():
        if len(cs) > 1:
            a0, b0 = restrict(cs[0], L)
            for c in cs[1:]:
                a, b = restrict(c, L)
                r = Fraction(a, a0) if a0 != 0 else Fraction(b, b0)
                kappas.append({"cells": [list(cs[0]), list(c)], "kappa": str(r),
                               "square_class": squarefree_class(r)})
    g = 1 + Fraction(2 ** n, 8) * (n - 4)
    assert g.denominator == 1
    g = int(g)
    ncomp = 2 ** (k - 1 - n) if branch else 2 ** (k - n)
    selfint = Fraction(2 ** n, 4) * (n - k + 2)
    KC = (Fraction(k, 2) - 3) * 2 ** (n - 1)
    return {"n": n, "genus": g, "branch": bool(branch), "components": ncomp,
            "C2": str(selfint), "KC": str(KC), "degree": str(Fraction(2 ** n, 4)),
            "kappa": kappas,
            "rational_points_possible": all(x["square_class"] == 1 for x in kappas)}


def describe_line(L):
    m, S, D = L
    terms = []
    for coef, var in ((m, "m"), (S, "S"), (D, "D")):
        if coef == 0:
            continue
        s = ("" if abs(coef) == 1 else str(abs(coef))) + var
        terms.append(("-" if coef < 0 else "+") + s)
    t = "".join(terms)
    return (t[1:] if t.startswith("+") else t) + " = 0"


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    SL = special_lines()
    print("special lines:", len(SL))
    for s in SL:
        kind = []
        if s["cell_line"]:
            kind.append("cell %s (zero entry)" % (s["cell_line"],))
        if s["coincidence_pairs"]:
            kind.append("coincidence " + " ".join("%s=%s" % p for p in s["coincidence_pairs"]))
        mult = [len(intersection_points()[P]) for P in s["points"]]
        print("  %-14s pts(mult)=%s %s" % (describe_line(s["line"]), sorted(mult, reverse=True), "; ".join(kind)))
    out = {"special_lines": [], "per_configuration": {}}
    for s in SL:
        out["special_lines"].append({
            "line": list(s["line"]), "equation": describe_line(s["line"]),
            "cell_line": list(s["cell_line"]) if s["cell_line"] else None,
            "coincidence_pairs": [[list(a), list(b)] for a, b in s["coincidence_pairs"]],
            "multiple_points": [list(P) for P in s["points"]],
        })
    for c in cfg["configurations"]:
        A = [tuple(x) for x in c["cells"]]
        k = len(A)
        rows = []
        for s in SL:
            r = analyse(s["line"], A)
            cell = s["cell_line"]
            degenerate_nine = bool(cell) or bool(s["coincidence_pairs"])
            degenerate_A = (cell is not None and tuple(cell) in A) or any(
                a in A and b in A for a, b in s["coincidence_pairs"])
            r.update({"line": list(s["line"]), "equation": describe_line(s["line"]),
                      "degenerate_all_nine": degenerate_nine, "degenerate_within_A": degenerate_A,
                      "kind": ("branch cell line" if r["branch"] else
                               "non-branch cell line" if cell else
                               "coincidence line" if s["coincidence_pairs"] else "other")})
            rows.append(r)
        out["per_configuration"][c["name"]] = rows
        low = [r for r in rows if r["genus"] <= 1]
        print("%s (k=%d, board %s): curves of genus <= 1 over special lines" % (c["name"], k, c["board"]))
        for r in sorted(low, key=lambda r: (r["genus"], r["kind"], r["equation"])):
            print("   g=%d n=%d %-15s %-20s comps=%-3d C^2=%-4s KC=%-3s deg=%s  degenerate(9)=%s  kappa classes=%s" % (
                r["genus"], r["n"], r["equation"], r["kind"], r["components"], r["C2"], r["KC"], r["degree"],
                r["degenerate_all_nine"], sorted(set(x["square_class"] for x in r["kappa"]))))
    json.dump(out, open(os.path.join(HERE, "lines.json"), "w"), separators=(",", ":"))


if __name__ == "__main__":
    main()
