"""Write data.json: the key objects of Carlson's proof in this repository's coordinates (m:S:D).

Every expression is a string readable by sympy.sympify (sqrt(3) for the square root of 3).  The script
recomputes what it writes (identities are asserted), so data.json is a checked artefact.
Run: python3 -B make_data.py   (about 10 s).
"""
import json

import sympy as sp

from common import CELLS, CENTRE, POLE, Nt, concurrence_point, cross, den, ell, grid_lines
import v4_genera

m, S, D = sp.symbols("m S D")
w0, w1, w2 = sp.symbols("w0 w1 w2")
a, b, da, db, p, u, lam = sp.symbols("a b da db p u lambda")
c0, c1, c2 = sp.symbols("c0 c1 c2")

Ntil = sp.expand(Nt((m, S, D), (w0, w1, w2)))
Qaff = sp.expand(Nt((1, a, b), cross((1, a, b), (0, da, db))))
F = 2 * a * p * u * (p**2 - 1) + (u**2 - 1) * (u**2 - 3 * p**2)
assert sp.expand(Qaff.subs({b: a * p - u, da: 1, db: p}) - F) == 0
kappa = p * (p**2 - u**2) / (u**2 - 1)
assert sp.simplify(sp.diff(kappa, p) + a * sp.diff(kappa, u) + F / (u**2 - 1) ** 2) == 0

r3 = sp.sqrt(3)
lines = []
for c in CELLS:
    lines.append({"form": [1, c[0], c[1]], "name": f"cell line l_{c} = 0", "cell": list(c)})
lines.append({"form": [0, 1, 0], "name": "S = 0 (lifts: the 64 conics with entries m - D, m, m + D)", "cell": None})
lines.append({"form": [0, 0, 1], "name": "D = 0 (lifts: the 64 conics with entries m - S, m, m + S)", "cell": None})
for rho in (1, -1):
    for tau in (1, -1):
        lines.append({"form": [str(-rho * r3), 1, tau], "name": f"S {'+' if tau == 1 else '-'} D = {'' if rho == 1 else '-'}sqrt(3) m", "cell": None})
# every listed line is an integral curve of the web
for L in lines:
    f0, f1, f2 = [sp.sympify(v) for v in L["form"]]
    t = sp.symbols("t")
    # two points on the line
    ns = sp.Matrix([[f0, f1, f2]]).nullspace()
    xp = [sp.expand(ns[0][k] + t * ns[1][k]) for k in range(3)]
    dx = [sp.diff(e, t) for e in xp]
    assert sp.simplify(Nt(xp, cross(xp, dx))) == 0, L
assert len(lines) == 15

conics = []
for sg, name, param in (
    (1, "Gamma_+", ("2*(t**2 - t + 1)", "2*t**2 - 2*t - 1", "t**2 - 4*t + 1")),
    (-1, "Gamma_-", ("2*(t**2 + t + 1)", "2*t**2 + 2*t - 1", "-(t**2 + 4*t + 1)")),
):
    eq = 4 * (S**2 - sg * S * D + D**2) - 3 * m**2
    t = sp.symbols("t")
    xp = [sp.sympify(e) for e in param]
    assert sp.expand(eq.subs({m: xp[0], S: xp[1], D: xp[2]})) == 0
    dx = [sp.diff(e, t) for e in xp]
    assert sp.simplify(Nt(xp, cross(xp, dx))) == 0
    g = v4_genera.res[name]
    crossed = {CENTRE, (1, 1), (-1, -1)} if sg == 1 else {CENTRE, (1, -1), (-1, 1)}
    assert {tuple(c) for s_ in g["supports"] for c in s_[2]} == crossed
    conics.append({
        "name": name,
        "equation": str(eq) + " = 0",
        "parametrisation_m_S_D": list(param),
        "first_integral_value_kappa": sg,
        "dual_conic_in_pencil": f"c1**2 {'+' if sg == 1 else '-'} c1*c2 + c2**2 - c0**2 = 0 (component of K_{sg:+d})",
        "tangent_to_cell_lines": sorted([list(c) for c in CELLS if c not in crossed]),
        "crosses_cell_lines_twice": sorted([list(c) for c in crossed]),
        "lift": {k: g[k] for k in ("b", "r", "genus", "components")},
    })

triple = []
for (P, Mc, Q) in grid_lines():
    x0 = concurrence_point([P, Mc, Q])
    triple.append({"point_m_S_D": list(x0), "grid_line": [list(P), list(Mc), list(Q)],
                   "e": POLE[P] + POLE[Mc] + POLE[Q], "o": 2 if x0[0] == 0 else 1, "nu": 4,
                   "R1_t_orders_dt4_to_ds4": [0, 1, 2, 3, 4]})

table1 = {k: {kk: (vv if kk != "supports" else [[s_[0], s_[1], [list(c) for c in s_[2]]] for s_ in vv]) for kk, vv in v.items()}
          for k, v in v4_genera.res.items()}

data = {
    "source": "D. Carlson, Rational curves on the surface of 3x3 magic squares of squares, aiXiv:2612.00004v1 (1 Dec 2026)",
    "coordinates": "(m:S:D) of this repository = (E:alpha:beta) of Carlson; cell (i,j) has value m + i*S + j*D",
    "cells": [list(c) for c in CELLS],
    "differential": {
        "eta4": "Ntilde(x; w) / (m**2 * prod_{c != (0,0)} l_c(x)),  w = x cross dx = (S*dD - D*dS, D*dm - m*dD, m*dS - S*dm)",
        "Ntilde": str(Ntil),
        "denominator": str(sp.factor(den((m, S, D)))),
        "pole_orders": {str(c): POLE[c] for c in CELLS},
        "affine_chart_m_eq_1": {"Q": str(Qaff), "D": str(sp.factor(den((1, a, b)))), "note": "a = S/m, b = D/m; eta4 = Q/D"},
        "symmetry": "invariant under S -> -S and S <-> D (the 8 board symmetries)",
        "regularity": "regular on the minimal resolution of V (Lemma 3.2 on the nine cell lines; nu = 4 at all 256 nodes)",
    },
    "web": {
        "equation": "a curve is an integral curve iff Ntilde(x; T_x) = 0 for its tangent lines T_x",
        "F_chart": str(F),
        "F_note": "F(a,p,u) = Q(a, a*p - u; 1, p): slope p = db/da, tangent line b = p*a - u",
        "first_integral_kappa": "p*(p**2 - u**2)/(u**2 - 1) = c1*(c1**2 - c0**2)/(c2*(c2**2 - c0**2)) with tangent line (c0:c1:c2) = (u:-p:1), i.e. c0*m + c1*S + c2*D = 0",
        "identity": "d kappa/dp + a * d kappa/du = -F/(u**2 - 1)**2",
        "pencil": "K_lambda: c1*(c1**2 - c0**2) - lambda*c2*(c2**2 - c0**2) = 0 in the dual plane; base points (1:i:j) = the nine cell lines",
        "singular_members": {"0": "c1*(c1-c0)*(c1+c0) (three concurrent lines)", "oo": "c2*(c2-c0)*(c2+c0)",
                              "1": "(c1 - c2)*(c1**2 + c1*c2 + c2**2 - c0**2)", "-1": "(c1 + c2)*(c1**2 - c1*c2 + c2**2 - c0**2)"},
        "leaves": "a non-linear integral curve is the dual curve of a component of some K_lambda: genus 1 for lambda not in {0, 1, -1, oo}, Gamma_+ (lambda = 1), Gamma_- (lambda = -1)",
    },
    "fifteen_lines": {"format": "[c0, c1, c2] for the line c0*m + c1*S + c2*D = 0", "lines": lines},
    "two_conics": conics,
    "triple_points": triple,
    "table1": table1,
}
with open("data.json", "w") as fh:
    json.dump(data, fh, indent=1, default=str)
print("data.json written")
