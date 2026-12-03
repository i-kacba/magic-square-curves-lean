"""Catalogue of the known curves of geometric genus <= 1 on the seven-square resolutions X~_A, with
(K.Y, Y^2, delta(Y), node incidence) computed on the resolution (PART4.md section 3).

Sources:
  * every line and smooth conic of the low-degree census with seven cells (search/low-degree/census.json),
    over Q and over quadratic fields;
  * the cell-line (branch-line) lifts of lines.json (REPORT.md Proposition 7.1);
  * the two higher-degree families checked by the referee of PART3 (the quartic lifts on 7g are census
    conics; the plane quartic of surfaces/quotients on 7d is entered from the referee's analysis).

Local analysis for a smooth plane curve C of degree d <= 2 (rational normalisation), as in
exotic/second/REPORT.md section 2.3 and exotic/second/scripts/negativity.py, but computed from the exact
equation of C (no parametrisation, so conics over number fields are covered):
  * tangency of one cell c (order 2): 2^r branches paired by e_c, meeting with multiplicity 1;
  * crossing point of a, b in A on C, orders (1, v): 2^(r-1) branches paired by e_b, multiplicity v;
  * kept triple point, orders (1, 1, 1): separated on the node curve; (1, 1, 2): paired by the tangent cell;
a pair lies on Y iff its pairing element is in the stabiliser H_Y = span of the inertia masks
(mod the all-ones vector).  Then K.Y = 2^(r-1) d, Y^2 = 2g - 2 + 2 delta - K.Y, checked against the orbit
formula Y^2 = 2^r (d^2 - sum mu_p^2) - sum_{cosets} Y.gY and against the census genus and r.
Node incidence: Y.E_p = 2^(r-1) for each kept triple point p on C, and Y meets 2^(r - dim(H_Y cap <e_a,e_b,e_c>))
distinct node curves over p.

  python surfaces/invariants/curve_catalogue.py
"""
import json
import os
from itertools import combinations

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
m, S, D = sp.symbols("m S D")


def f2rank(vecs):
    rows = [int("".join(map(str, v)), 2) for v in vecs if any(v)]
    rank = 0
    while rows:
        piv = max(rows)
        top = piv.bit_length() - 1
        rows = [x ^ piv if (x >> top) & 1 else x for x in rows if x != piv]
        rows = [x for x in rows if x]
        rank += 1
    return rank


def is_zero(x):
    return sp.simplify(sp.radsimp(sp.expand(x))) == 0


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def proportional(p, q):
    return all(is_zero(x) for x in cross(p, q))


def conic_matrix(rec):
    if rec.get("conic_matrix_exact"):
        r = sp.sqrt(rec["sqrt_d"])
        e = [sp.Rational(a) + sp.Rational(b) * r for a, b in rec["conic_matrix_exact"]]
        return sp.Matrix(3, 3, e)
    q = sp.sympify(rec["equation"].split("=")[0], locals={"m": m, "S": S, "D": D})
    X = [m, S, D]
    return sp.Matrix(3, 3, lambda i, j: sp.diff(q, X[i], X[j]) / 2)


def line_vector(rec):
    q = sp.sympify(rec["equation"].split("=")[0], locals={"m": m, "S": S, "D": D})
    return [sp.diff(q, v) for v in (m, S, D)]


def analyse(rec, A):
    n = len(A)
    L = {c: [1, c[0], c[1]] for c in A}
    if rec["curve_type"] == "line":
        d, lv = 1, line_vector(rec)
        on = lambda P: is_zero(sum(a * b for a, b in zip(lv, P)))
        tangent = {c: False for c in A}
        tpoint = {}
    else:
        d, M = 2, conic_matrix(rec)
        adj = M.adjugate()
        on = lambda P: is_zero((sp.Matrix(P).T * M * sp.Matrix(P))[0])
        tangent = {c: is_zero((sp.Matrix(L[c]).T * adj * sp.Matrix(L[c]))[0]) for c in A}
        tpoint = {c: list(adj * sp.Matrix(L[c])) for c in A if tangent[c]}
    # crossing points of A lying on C, with the cells through them
    pts = []
    for a, b in combinations(A, 2):
        P = cross(L[a], L[b])
        if not on(P):
            continue
        for Q in pts:
            if proportional(Q["P"], P):
                Q["cells"].update((a, b))
                break
        else:
            pts.append({"P": P, "cells": {a, b}})
    places = []        # (cells -> order)
    for Q in pts:
        orders = {}
        for c in Q["cells"]:
            orders[c] = 2 if (tangent[c] and proportional(tpoint[c], Q["P"])) else 1
        places.append(orders)
    for c in A:
        on_c = sum(1 for Q in pts if c in Q["cells"])
        if tangent[c]:
            if not any(c in Q["cells"] and proportional(tpoint[c], Q["P"]) for Q in pts):
                places.append({c: 2})
        else:
            for _ in range(d - on_c):
                places.append({c: 1})
    idx = {c: k for k, c in enumerate(A)}
    vec = lambda cs: [1 if c in cs else 0 for c in A]
    ones = [1] * n
    masks = [vec([c for c, v in o.items() if v % 2]) for o in places]
    gens = [x for x in masks if any(x)] + [ones]
    r = f2rank(gens) - 1
    inH = lambda cs: f2rank(gens + [vec(cs)]) == f2rank(gens)
    B = sum(1 for x in masks if any(x))
    g_rh = int(1 - 2 ** r + sp.Rational(B * 2 ** r, 4)) if r >= 1 else 0
    delta, other, mu2, EY, nodes = 0, 0, 0, 0, 0
    flags = []
    for o in places:
        cells = sorted(o, key=lambda c: o[c])
        vs = [o[c] for c in cells]
        if len(o) == 1:
            c, v = cells[0], vs[0]
            if v == 2:
                if inH([c]):
                    delta += 2 ** (r - 1)
                else:
                    other += 2 ** r
        elif len(o) == 2:
            a, b = cells
            v = vs[1]
            if vs[0] != 1:
                flags.append("crossing orders %s" % vs)
            elif inH([b]):
                delta += 2 ** (r - 2) * v
            else:
                other += 2 ** (r - 1) * v
        elif len(o) == 3:
            mu2 += 1
            EY += 2 ** (r - 1)
            W = [vec([c]) for c in o]
            dim_cap = r + 3 - (f2rank(gens + W) - 1)
            nodes += 2 ** (r - dim_cap)
            if vs[:2] != [1, 1]:
                flags.append("triple orders %s" % vs)
            elif vs[2] == 2:
                c = cells[2]
                if inH([c]):
                    delta += 2 ** (r - 2)
                else:
                    other += 2 ** (r - 1)
        else:
            flags.append("more than three cells")
    KY = 2 ** (r - 1) * d
    g = rec["genus"]
    Y2 = 2 * g - 2 + 2 * delta - KY
    Y2_orbit = 2 ** r * (d * d - mu2) - other
    return {"r": r, "B": B, "genus_rh": g_rh, "K.Y": KY, "delta": delta, "Y^2": Y2, "Y^2_orbit": Y2_orbit,
            "node_incidence": EY, "node_curves_met": nodes, "components": 2 ** (6 - r), "flags": flags}


def singular_plane_curve(rec, orb):
    """Plane data of a singular plane curve: multiplicities mu_p at the kept triple points, K.Y = 2^(r-1) d,
    the orbit divisor D^2 = 64 (d^2 - sum mu_p^2) and the identity n (Y^2 + I) = D^2 (I = sum of the
    intersections of Y with the other components).  delta(Y) and Y^2 need the local analysis at the
    singular points of C and are not computed here: 2 delta + I = D^2/n - 2g + 2 + K.Y."""
    A = [tuple(c) for c in rec["cells"]]
    F = sp.sympify(rec["equation"].replace("^", "**").split("=")[0], locals={"m": m, "S": S, "D": D})
    d = sp.Poly(F, m, S, D).total_degree()
    L = {c: [1, c[0], c[1]] for c in A}
    trip = set()
    for a, b in combinations(A, 2):
        P = cross(L[a], L[b])
        cells = [c for c in A if is_zero(sum(x * y for x, y in zip(L[c], P)))]
        if len(cells) == 3:
            g = [x for x in P if x != 0][0]
            trip.add(tuple(sp.Rational(x, g) for x in P))
    mu = {}
    e1, e2 = sp.symbols("e1 e2")
    for P in trip:
        i = next(k for k in range(3) if P[k] != 0)
        rest = [k for k in range(3) if k != i]
        sub = {(m, S, D)[i]: P[i], (m, S, D)[rest[0]]: P[rest[0]] + e1, (m, S, D)[rest[1]]: P[rest[1]] + e2}
        f = sp.Poly(sp.expand(F.subs(sub, simultaneous=True)), e1, e2)
        mu[str(P)] = min(sum(mon) for mon in f.monoms()) if not f.is_zero else None
    r, g = rec["r"], rec["genus"]
    n = 2 ** (6 - r)
    KY = 2 ** (r - 1) * d
    D2 = 64 * (d * d - sum(v * v for v in mu.values() if v))
    return {"configuration": orb[frozenset(A)], "source": "census (singular plane curve)", "curve": rec["equation"],
            "field": rec["curve_field"], "plane_degree": d, "cells": rec["cells"], "genus": g, "r": r,
            "K.Y": KY, "Y^2": None, "delta": None, "components": n,
            "node_incidence": 2 ** (r - 1) * sum(v for v in mu.values() if v), "node_curves_met": None,
            "triple_point_multiplicities": mu, "orbit_D^2": D2,
            "identity": "2 delta + I = %s, I = sum of Y.Y' over the other components" % (D2 // n - 2 * g + 2 + KY),
            "flags": ["delta and Y^2 need the local analysis at the cusps (PART5.md, State for resumption)"]}


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))["configurations"]
    orb = {frozenset(map(tuple, o)): c["name"] for c in cfg for o in c["orbit"]}
    census = json.load(open(os.path.join(ROOT, "search", "low-degree", "census.json")))["records"]
    neg = json.load(open(os.path.join(ROOT, "exotic", "second", "data", "negativity.json")))["records"]
    negkey = {(x["configuration"], x["curve"], tuple(map(tuple, x["cells"]))): x for x in neg}
    out, checks = [], {"records": 0, "r_ok": 0, "genus_ok": 0, "orbit_ok": 0, "negativity_agree": 0,
                       "negativity_compared": 0}
    for rec in census:
        if rec["k"] != 7 or rec["curve_type"] not in ("line", "conic"):
            continue
        A = [tuple(c) for c in rec["cells"]]
        name = orb[frozenset(A)]
        res = analyse(rec, A)
        checks["records"] += 1
        checks["r_ok"] += res["r"] == rec["r"]
        checks["genus_ok"] += res["genus_rh"] == rec["genus"]
        checks["orbit_ok"] += res["Y^2"] == res["Y^2_orbit"]
        key = (name, rec.get("equation"), tuple(A))
        if key in negkey:
            checks["negativity_compared"] += 1
            nk = negkey[key]
            checks["negativity_agree"] += (nk["Y^2"] == res["Y^2"] and nk["delta"] == res["delta"]
                                           and nk["K.Y"] == res["K.Y"])
        out.append({"configuration": name, "source": "census", "curve": rec.get("equation") or
                    ("conic over %s, matrix %s" % (rec["curve_field"], rec["conic_matrix_exact"])),
                    "field": rec["curve_field"], "plane_degree": 1 if rec["curve_type"] == "line" else 2,
                    "cells": rec["cells"], "genus": rec["genus"], **res})
    # cell-line lifts (branch lines), from lines.json
    lines = json.load(open(os.path.join(HERE, "lines.json")))
    for c in cfg:
        if c["k"] != 7:
            continue
        per = lines["per_configuration"]
        lst = per[c["name"]] if isinstance(per, dict) else None
        if lst is None:
            continue
        for x in lst:
            if x.get("branch") and x["genus"] <= 1:
                out.append({"configuration": c["name"], "source": "lines.json (cell line)",
                            "curve": x["equation"], "field": "Q", "plane_degree": 1, "genus": x["genus"],
                            "K.Y": int(x["KC"]), "Y^2": int(sp.Rational(x["C2"])), "components": x["components"],
                            "delta": (int(sp.Rational(x["C2"])) + int(x["KC"])) // 2 + 1 - x["genus"],
                            "node_incidence": None, "node_curves_met": None, "flags": []})
    # lifts of the eight coincidence lines through P0 = (1:0:0), canonical cells (origin_lines.py, run first);
    # each component contains exactly one coset x.H_Y of the 64 points over P0
    path = os.path.join(HERE, "origin_lines.json")
    if os.path.exists(path):
        for name, data in json.load(open(path)).items():
            for line, x in data["lines"].items():
                if x["genus"] > 1:
                    continue
                out.append({"configuration": name, "source": "origin_lines.json (line through P0)", "curve": line,
                            "field": "Q", "plane_degree": 1, "cells": data["cells"], "genus": x["genus"],
                            "r": x["r"], "K.Y": x["K.Y"], "Y^2": x["Y^2"], "delta": x["delta"],
                            "components": x["components"], "node_incidence": x["node_incidence"],
                            "node_curves_met": x["node_curves_met"],
                            "points_over_P0": {"per_component": x["points_per_component"],
                                               "stabiliser": x["stabiliser"]}, "flags": x["flags"]})
    # the census quartic of genus one with two cusps: plane data and the orbit identity only
    rec = next(r for r in census if r["k"] == 7 and r["curve_type"].startswith("quartic"))
    out.append(singular_plane_curve(rec, orb))
    # the plane quartic of surfaces/quotients on 7d (referee of PART3, section 3)
    out.append({"configuration": "7d", "source": "surfaces/quotients Theorem 7; PART3 referee",
                "curve": "X^4 + 4X^3 X' + 2X^2 - 4X X' + 1 = 0 (Z = -R(X), progression chart of A2)",
                "field": "Q", "plane_degree": 4, "genus": 0, "K.Y": 8, "Y^2": -10, "delta": 0, "components": 16,
                "node_incidence": 6, "node_curves_met": 3, "flags": ["entered from the referee's analysis"]})
    json.dump({"checks": checks, "curves": out}, open(os.path.join(HERE, "curve_catalogue.json"), "w"), indent=1)
    print("checks:", checks)
    from collections import Counter
    for name in sorted({x["configuration"] for x in out}):
        cnt = Counter((x["genus"], x["K.Y"], x["Y^2"], x["delta"]) for x in out if x["configuration"] == name)
        print(name, sorted(cnt.items()))


if __name__ == "__main__":
    main()
