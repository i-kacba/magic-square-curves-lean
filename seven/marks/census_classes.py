#!/usr/bin/env python3
"""Which low-degree census curves have a constant mark class (PART2.md, section 1.5).

For a rational curve (m, S, D)(t, u) of the census and a complete line L of its configuration
(three kept cells in arithmetic progression with step delta_L in {D, S, S+D, S-D}), the class of
delta_L on the lift is constant iff delta_L * c_ref lies, modulo constants and squares in Q(t), in
the span of the products of kept cells (whose square classes are trivial on the lift; c_ref any
kept cell). Classes are vectors over F_2 indexed by the irreducible factors over Q.
Prediction (PART2.md, Proposition 1.4): for a rational curve this happens iff the curve is a
line through the triple point of L.
Run: nice -n 19 .venv/bin/python -B seven/marks/census_classes.py
"""
import json
from itertools import product
from pathlib import Path

import sympy as sp

LINES = {**{f"row{i}": ([(i, j) for j in (-1, 0, 1)], "D", (-i, 1, 0)) for i in (-1, 0, 1)},
         **{f"col{j}": ([(i, j) for i in (-1, 0, 1)], "S", (-j, 0, 1)) for j in (-1, 0, 1)},
         "diag+": ([(k, k) for k in (-1, 0, 1)], "S+D", (0, 1, -1)),
         "diag-": ([(k, -k) for k in (-1, 0, 1)], "S-D", (0, 1, 1))}


def classvec(expr, t, u, basis):
    fl = sp.factor_list(sp.expand(expr), t, u)
    vec = {}
    for f, e in fl[1]:
        if f.free_symbols and e % 2:
            key = sp.srepr(sp.Poly(f, t, u).monic().as_expr()) if False else str(sp.Poly(f, t, u).monic().as_expr())
            vec[key] = 1
    return frozenset(vec)


def in_span(target, gens):
    basis = []
    for g in gens:
        v = set(g)
        for b in basis:
            if min(b) in v:
                v ^= b
        if v:
            basis.append(v)
    # reduce target (Gaussian elimination with pivot = min element of each reduced vector)
    basis2 = []
    for v in basis:
        for b in basis2:
            if min(b) in v:
                v ^= b
        if v:
            for b in basis2:
                if min(v) in b:
                    b ^= v
            basis2.append(v)
    v = set(target)
    for b in basis2:
        if min(b) in v:
            v ^= b
    return not v


def main():
    root = Path(__file__).resolve().parents[2]
    recs = json.load(open(root / "search/low-degree/census.json"))["records"]
    agree = disagree = 0
    out = []
    for r in recs:
        if r["curve_field"] != "Q" or r["k"] != 7 or "param_vars" not in r:
            continue
        t, u = sp.symbols(r["param_vars"])
        m, S, D = [sp.sympify(e, locals={r["param_vars"][0]: t, r["param_vars"][1]: u}) for e in r["param"]]
        cells = {tuple(c): sp.expand(m + c[0] * S + c[1] * D) for c in r["cells"]}
        if any(v == 0 for v in cells.values()):
            continue
        keys = list(cells)
        ref = keys[0]
        gens = [classvec(cells[k] * cells[ref], t, u, None) for k in keys[1:]]
        step = {"D": D, "S": S, "S+D": S + D, "S-D": S - D}
        is_line = r["curve_type"] == "line"
        if is_line:
            coeffs = sp.Poly(sp.sympify(r["equation"].split("=")[0], locals={"m": sp.Symbol("m"), "S": sp.Symbol("S"), "D": sp.Symbol("D")}),
                             sp.symbols("m S D")).as_expr()
        for name, (lcells, st, tp) in LINES.items():
            if not all(tuple(c) in cells for c in lcells):
                continue
            if step[st] == 0:
                continue
            const = in_span(classvec(step[st] * cells[ref], t, u, None), gens)
            through = False
            if is_line:
                M, SS, DD = sp.symbols("m S D")
                through = sp.simplify(coeffs.subs({M: tp[0], SS: tp[1], DD: tp[2]})) == 0
            if r["genus"] == 0:               # rational lift: prediction applies
                pred = is_line and through
                if const == pred:
                    agree += 1
                else:
                    disagree += 1
            if const:
                out.append((r["mask"], r["curve_type"], r["equation"], name, f"constant class, lift genus {r['genus']}",
                            "degenerate" if r["degenerate"] else "", "through triple point" if through else ""))
    for o in out:
        print(*o, sep=" | ")
    print(f"rational lifts, (curve, complete line) pairs: agree with the prediction {agree}, disagree {disagree}")


if __name__ == "__main__":
    main()
