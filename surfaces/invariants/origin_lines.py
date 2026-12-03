"""Lifts of the eight coincidence lines through P0 = (1:0:0) to the seven-square resolutions, and the
64 points over P0 they pass through (PART5.md section 1).

The 64 points over P0 are the sign vectors x_c = +-1 (c in A) modulo the common sign; the sign group
G = {+-1}^A / +-1 permutes them simply transitively.  A line L through P0 is smooth there and P0 lies on no
cell line, so pi is etale over P0: every one of the 64 points lies on exactly one component of the lift of
L, and the component through x contains exactly the coset x.H_Y (H_Y = stabiliser of the component,
spanned by the inertia masks).  Invariants of the components: curve_catalogue.analyse.

Two components through the same point x of the lifts of two different lines L, L' meet only over P0
(the lines meet only there), transversally, in the points x.(H_L cap H_L').

  python surfaces/invariants/origin_lines.py
"""
import json
import os
from itertools import product

from curve_catalogue import analyse

HERE = os.path.dirname(os.path.abspath(__file__))
LINES = {"S = 0": (0, 1, 0), "D = 0": (0, 0, 1), "S = D": (0, 1, -1), "S = -D": (0, 1, 1),
         "S = 2D": (0, 1, -2), "S = -2D": (0, 1, 2), "D = 2S": (0, -2, 1), "D = -2S": (0, 2, 1)}


def span_mod_ones(gens, n):
    """Elements of the F2-span of gens in F2^n modulo the all-ones vector, as canonical tuples."""
    ones = (1,) * n
    canon = lambda v: min(v, tuple(1 - x for x in v))
    S = {canon((0,) * n)}
    for g in gens:
        S |= {canon(tuple((a + b) % 2 for a, b in zip(s, g))) for s in S}
    return sorted(S)


def masks_of(rec, A):
    """Inertia masks of the line, recomputed as in curve_catalogue.analyse (orders are 1 on a line)."""
    import sympy as sp
    m, S, D = sp.symbols("m S D")
    q = sp.sympify(rec["equation"].split("=")[0], locals={"m": m, "S": S, "D": D})
    lv = [sp.diff(q, v) for v in (m, S, D)]
    L = {c: [1, c[0], c[1]] for c in A}
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    pts = {}
    for c in A:
        P = cross(lv, L[c])
        key = None
        for k in pts:
            if all(x == 0 for x in cross(list(k), P)):
                key = k
        if key is None:
            g = [x for x in P if x != 0][0]
            key = tuple(sp.Rational(x, g) for x in P)
            pts[key] = []
        pts[key].append(c)
    return [tuple(1 if c in cs else 0 for c in A) for cs in pts.values()]


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))["configurations"]
    out = {}
    for c in cfg:
        if c["k"] != 7:
            continue
        A = [tuple(x) for x in c["cells"]]
        n = len(A)
        rows = {}
        for name, (a0, a1, a2) in LINES.items():
            eq = "%d*m + %d*S + %d*D = 0" % (a0, a1, a2)
            rec = {"curve_type": "line", "equation": eq, "genus": 0}
            res = analyse(rec, A)
            rec["genus"] = res["genus_rh"]
            res = analyse(rec, A)
            H = span_mod_ones([mk for mk in masks_of(rec, A) if any(mk)], n)
            assert len(H) == 2 ** res["r"], (name, len(H), res["r"])
            rows[name] = {"genus": res["genus_rh"], "r": res["r"], "components": res["components"],
                          "K.Y": res["K.Y"], "Y^2": res["Y^2"], "delta": res["delta"],
                          "node_incidence": res["node_incidence"], "node_curves_met": res["node_curves_met"],
                          "points_per_component": 2 ** res["r"],
                          "stabiliser": ["".join(map(str, h)) for h in H], "flags": res["flags"]}
        # pairwise intersections at the 64 points of the components through one point x0
        names = list(rows)
        inter = {}
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                Ha, Hb = set(rows[a]["stabiliser"]), set(rows[b]["stabiliser"])
                inter[a + " | " + b] = len(Ha & Hb)
        out[c["name"]] = {"cells": c["cells"], "lines": rows, "intersections_through_x0": inter}
        print(c["name"])
        for nm, r in rows.items():
            print("   %-8s g=%-3s r=%d comps=%-3d K.Y=%-3d Y^2=%-4d delta=%d nodes=%s/%s  points/comp=%d" % (
                nm, r["genus"], r["r"], r["components"], r["K.Y"], r["Y^2"], r["delta"], r["node_incidence"],
                r["node_curves_met"], r["points_per_component"]))
    json.dump(out, open(os.path.join(HERE, "origin_lines.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
