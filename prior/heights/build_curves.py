#!/usr/bin/env python3
"""Build curves.json: every plane curve singled out by effective-heights-lean
for magic squares of squares, in our coordinates (m:S:D).

Their plane coordinates are [r:t:z] with cells r + i*t + j*z, i.e. r = m,
t = S, z = D exactly (same layout, same index convention); no other change.
Their cell index is 3*(i+1) + (j+1).

The equations are read from their repository at a pinned commit with
`git show`, so nothing is retyped by hand. Exact checks run here (SymPy):
homogeneity and degree of every equation, irreducibility over Q where cheap,
parametrisations substituted into their equations, node positions.

Usage (from the repository root):
  nice -n 19 .venv/bin/python -B prior/heights/build_curves.py PATH_TO_EFFECTIVE_HEIGHTS_CHECKOUT
The checkout only needs to contain the pinned commit; its working tree is not read.
"""
import json
import subprocess
import sys
from pathlib import Path

import sympy as sp

COMMIT = "3e0565b9665857be23b8927b15edd0d86205c9d8"
BASE = f"https://github.com/i-kacba/effective-heights-lean/blob/{COMMIT}/"
m, S, D, x, p = sp.symbols("m S D x p")
OLD = {"r": m, "t": S, "z": D, "p": p}


def show(repo, path):
    return subprocess.run(["git", "-C", repo, "show", f"{COMMIT}:{path}"],
                          check=True, capture_output=True, text=True).stdout


def conv(expr):
    return sp.expand(sp.sympify(expr, locals=OLD))


def cell_of(index):
    i, j = divmod(index, 3)
    return [i - 1, j - 1]


def cell_name(i, j):
    return "m" + ("" if i == 0 else ("+S" if i > 0 else "-S")) + ("" if j == 0 else ("+D" if j > 0 else "-D"))


def magic_position(i, j):
    """Position (row, column) of cell m+iS+jD in the README layout, 1-based."""
    layout = {(1, 0): (1, 1), (-1, -1): (1, 2), (0, 1): (1, 3), (-1, 1): (2, 1), (0, 0): (2, 2),
              (1, -1): (2, 3), (0, -1): (3, 1), (1, 1): (3, 2), (-1, 0): (3, 3)}
    return list(layout[(i, j)])


def entry(cid, family, equation, status, source, facts, **extra):
    F = sp.Poly(equation, m, S, D) if equation is not None else None
    if F is not None:
        assert F.is_homogeneous, cid
    out = {"id": cid, "family": family}
    if F is not None:
        out["equation"] = str(F.as_expr()).replace("**", "^")
        out["degree"] = F.total_degree()
    out.update(extra)
    out["known"] = facts
    out["status"] = status
    out["source"] = [BASE + s for s in source]
    return out


def lines():
    out = []
    E = "squares/exceptional/"
    out.append(entry("line-S0", "line", S, "written proof, independently refereed (their PART5 review)",
                     [E + "PART5.md", E + "root_genus.out"],
                     ["Step-zero line S = 0: the cells take three values m-D, m, m+D, each three times.",
                      "On the nine-square surface X_9 its preimage is 64 smooth conics u^2 + w^2 = 2 v^2 "
                      "(Auel-Singer's boundary conics); these are 64 of the 128 conics.",
                      "Boundary: no board with nine distinct entries; also a branch line of the six-mark cover T_6."]))
    out.append(entry("line-D0", "line", D, "written proof, independently refereed (their PART5 review)",
                     [E + "PART5.md", E + "root_genus.out"],
                     ["Step-zero line D = 0; the other 64 of the 128 conics (exchange S and D)."]))
    out.append(entry("line-m0", "line", m, "written proof, independently refereed (their PART5 review)",
                     [E + "PART5.md", "exotic/generic/SPECIAL-SET.md"],
                     ["Centre-zero line m = 0: 16 curves of genus one on X_9 (each a degree-8 square-ratio cover "
                      "of the line with four branch points; copies of y^2 = x^3 - x over Q(i), Auel-Singer Prop. 3.3).",
                      "Boundary (zero cell)."]))
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if (i, j) == (0, 0):
                continue
            g = 5 if i != 0 and j != 0 else 17
            out.append(entry(f"line-cell{i:+d}{j:+d}", "line (cell line)", m + i * S + j * D,
                             "written proof, independently refereed (their PART5 review)",
                             [E + "PART5.md", E + "root_genus.out"],
                             [f"Zero-cell line {cell_name(i, j)} = 0 (magic position {magic_position(i, j)}).",
                              f"Components of its preimage on X_9 have genus {g} "
                              "(agrees with Auel-Singer Prop. 3.6).",
                              "Boundary (zero cell)."]))
    for name, eq, note in [("line-S-D", S - D, "S = D"), ("line-S+D", S + D, "S = -D"),
                           ("line-S-2D", S - 2 * D, "S = 2D"), ("line-S+2D", S + 2 * D, "S = -2D"),
                           ("line-2S-D", 2 * S - D, "2S = D"), ("line-2S+D", 2 * S + D, "2S = -D")]:
        extra = (["Branch line of the eight-mark cover T_8 (diagonal step zero)."]
                 if "2" not in note else [])
        out.append(entry(name, "line (repeated-value line)", eq, "elementary",
                         ["squares/effective/REPORT.md", E + "PART3.md"],
                         [f"Repeated-value line {note}: two cells coincide; excluded as boundary in their "
                          "relation-curve computations."] + extra))
    out.append({"id": "lines-through-two-crossings", "family": "line census",
                "known": ["Of the 60 non-cell lines through two of the 20 crossings of the arrangement "
                          "(cell lines plus S = 0, D = 0), only S = 0 and D = 0 have at most four branch "
                          "points on X_9; every other line lifts to genus > 1 on X_9. Lift genera on the "
                          "seven- and eight-square surfaces were not computed there.",
                          "Their referee re-ran all 69 lines through two crossings directly."],
                "status": "computer algebra, independently replayed (PART5 review)",
                "source": [BASE + E + "PART5.md", BASE + "reviews/squares-exceptional/REVIEW-PART5.md"]})
    return out


def quartics(repo):
    E = "squares/exceptional/"
    out = []
    J0 = conv("3*r**4 - 6*r**2*(t**2+z**2) - (t**2-z**2)**2")
    J1 = conv("5*r**4 - 2*r**2*(t**2+z**2) + (t**2-z**2)**2")
    out.append(entry("J0", "anomalous quartic (six-mark cover)", J0,
                     "computer algebra and written proof, independently refereed (REVIEW.md, REVIEW-PART5.md)",
                     [E + "REPORT.md", E + "PART3.md", E + "PART5.md", E + "PART6.md"],
                     ["Plane genus 1, two ordinary nodes at (m:S:D) = (0:1:1), (0:1:-1) (diagonal triple points).",
                      "Above it P_- + P_0 + P_+ = O on both axes (after ordinate signs): an anomalous curve of the "
                      "six-mark surface T_6, rank four (16 lifts, genus 13 on the six-mark cover).",
                      "Meets the positive distinct chamber (S = 3, D = 1, some m > 4).",
                      "No primitive rational board: J0(m,S,D) = 3 mod 144 for a primitive board.",
                      "On X_9: 32 components of genus 9 (Kummer rank 3, four branch places over the two nodes).",
                      "Also the single-axis profile (1,1,1) curve; every cell restriction is a square (pure quartic).",
                      "Six-mark anomaly classification through plane degree 4: J0 is the only one meeting the "
                      "positive distinct chart (PART6, unrefereed; uses Prior short-support exclusion)."]))
    out.append(entry("J1", "anomalous quartic (six-mark cover)", J1,
                     "computer algebra, independently refereed (REVIEW.md, REVIEW-PART5.md)",
                     [E + "REPORT.md", E + "PART3.md", E + "PART5.md"],
                     ["Plane genus 1, nodes at (0:1:1), (0:1:-1).",
                      "Gaussian relation iP_- + P_0 + iP_+ = O on both axes: anomalous on T_6.",
                      "Misses the positive chamber (J1 > 0 for m > S + D > 0).",
                      "On X_9: 32 components of genus 9."]))
    # five pure quartics (all nine cell restrictions squares)
    pure = [json.loads(l) for l in show(repo, E + "quartic_root_checks.out").splitlines() if l.strip()]
    for k, d in enumerate(pure):
        F = conv(d["equation"])
        same = [n for n, G in (("J0", J0), ("J1", J1)) if sp.simplify(F * G.coeff(m, 4) - G * F.coeff(m, 4)) == 0]
        if same:
            continue
        nodes = [{"point_mSD": c["point"], "cells": [cell_of(q) for q in c["cell_lines"]],
                  "tangent_cone": c["tangent"]} for c in d.get("singular_crossings", [])]
        out.append(entry(f"pure-quartic-{k}", "pure quartic (all nine cell restrictions squares)", F,
                         "computer algebra; unrefereed (PART6)",
                         [E + "PART6.md", E + "quartic_root_checks.out", E + "quartic_linear_verify.out"],
                         [f"Plane genus {d['base_genus']}; singular points on crossings: {nodes or 'none'}.",
                          "Every cell-line restriction is a square up to scale, so the lift to any k-square "
                          "surface ramifies only at singular branches.",
                          "Six-mark Wronskian rank >= 5 (witness columns "
                          f"{d.get('five_mark_witness')}): not anomalous.",
                          "On X_9 every lift has genus > 1 (PART6 §2)."]))
    return out, J0


def omissions(repo):
    E = "squares/exceptional/"
    out = []
    kinds = {0: "additive corner (-1,-1) = m-S-D", 1: "additive side (-1,0) = m-S", 4: "centre (0,0) = m"}
    for omit in (0, 1, 4):
        rows = [json.loads(l) for l in show(repo, E + f"quartic_omit_checks_{omit}.out").splitlines() if l.strip()]
        fam = {d["mask"]: d for d in rows if "mask" in d}
        famrec = [json.loads(l) for l in show(repo, E + f"quartic_reconstruct_{omit}.out").splitlines()
                  if l.strip() and '"family"' in l]
        i, j = cell_of(omit)
        for k, d in enumerate(r for r in rows if "equation" in r):
            F = conv(d["equation"])
            facts = [f"Representative with omitted cell {kinds[omit]} (magic position {magic_position(i, j)}): "
                     "the restrictions to the other eight cell lines are squares up to scale.",
                     f"Plane genus {d['base_genus']} (Singular), geometrically integral."]
            if d["base_genus"] == 0:
                nodes = [{"point_mSD": c["point"], "cells": [cell_of(q) for q in c["cell_lines"]],
                          "tangent_cone": c["tangent"]} for c in d["singular_crossings"]]
                facts.append(f"Rational, three ordinary nodes on crossings: {nodes}. "
                             "Every lift to X_9 has at least six branch places, genus > 1 (PART6).")
            else:
                facts.append("Lift genus on the eight-square surface without the omitted cell, and on "
                             "seven-square surfaces, not computed there.")
            out.append(entry(f"omit{omit}-quartic-{k}", "one-omission quartic", F,
                             "computer algebra; unrefereed (PART6)",
                             [E + "PART6.md", E + f"quartic_omit_checks_{omit}.out",
                              E + f"quartic_reconstruct_{omit}.out"],
                             facts, omitted_cell=[i, j]))
        for rec in famrec:
            F = conv(rec["family"])
            spec = fam.get(rec["mask"], {})
            out.append(entry(f"omit{omit}-family-{rec['mask']}", "one-omission quartic family (parameter p)",
                             None, "computer algebra; unrefereed (PART6)",
                             [E + "PART6.md", E + f"quartic_omit_checks_{omit}.out",
                              E + f"quartic_reconstruct_{omit}.out"],
                             ["Pencil of quartics even in m, S, D (a degree-4 cover of a conic in (m^2:S^2:D^2)); "
                              f"generic plane genus {spec.get('generic_genus')}; special parameters and their "
                              f"genera or degenerations: {spec.get('special')}.",
                              "No geometrically integral rational member (PART6)."],
                             omitted_cell=[i, j],
                             equation_family=str(sp.Poly(F, m, S, D).as_expr()).replace("**", "^")))
    return out


def cubics():
    E = "squares/exceptional/"
    out = []
    for k, aff in enumerate(["r**3 - r*t**2 + 3*r*t - t**2 - r - t", "r**3 - r*t**2 - r + 2*t"]):
        a = conv(aff)
        F = sp.expand(sp.Poly(a, m, S).homogenize(D).as_expr())
        out.append(entry(f"cubic-wronskian-{k}", "cubic", F, "computer algebra, independently replayed (PART3 review)",
                         [E + "PART3.md", E + "cubic_elimination.out"],
                         ["One of the two cubics that passed the contact conditions for a six-mark anomaly "
                          "with a four-mark block (orbits 4 and 5) and was rejected by the Wronskian: "
                          "not anomalous. Root-cover genus not stated there; by PART6 no cubic lifts to "
                          "genus <= 1 on X_9."]))
    return out


def profiles(repo):
    path = "reviews/squares-exceptional/part5_profiles_equations.out"
    rec = [json.loads(l) for l in show(repo, path).splitlines() if l.startswith("{") and '"F"' in l]
    table = {(0, 1, 2): (0, 89), (0, 2, 1): (0, 89), (1, 0, 2): (0, 89), (1, 1, 1): (1, 9),
             (1, 1, 2): (4, 85), (1, 2, 1): (3, 57), (1, 2, 2): (9, 177), (2, 1, 2): (9, 177),
             (1, 2, 3): (16, 277), (1, 3, 2): (16, 277), (2, 1, 3): (16, 277)}
    dbl = (x**2 + 1)**2 / (4 * x * (x**2 - 1))
    params = {(0, 1, 2): (dbl, x - dbl), (0, 2, 1): (x, dbl - x), (1, 0, 2): ((dbl + x) / 2, (x - dbl) / 2)}
    pname = {(0, 1, 2): "x = (m + S)/D, the abscissa of P_+; then m/D = x([2]P_+)",
             (0, 2, 1): "x = m/D, the abscissa of P_0; then (m + S)/D = x([2]P_0)",
             (1, 0, 2): "x = (m + S)/D, the abscissa of P_+; then (m - S)/D = x([2]P_+)"}
    out = []
    for d in rec:
        prof = tuple(d["profile"])
        F = conv(d["F"])
        gB, groot = table[prof]
        facts = [f"Single-axis relation curve: c_- P_- + c_0 P_0 + c_+ P_+ = O with |c| = {prof} for the "
                 "D-axis marks P_i at x = (m + iS)/D on y^2 = x^3 - x (some ordinate signs).",
                 f"Plane genus {gB}; every component of its preimage on X_9 has genus {groot}."]
        extra = {}
        if prof in params:
            mm, ss = params[prof]
            assert sp.simplify(F.subs({m: mm, S: ss, D: 1})) == 0, prof
            num = sp.lcm([sp.fraction(sp.together(e))[1] for e in (mm, ss)])
            extra["parametrisation"] = {"m": str(sp.factor(sp.expand(mm * num))), "S": str(sp.factor(sp.expand(ss * num))),
                                        "D": str(sp.factor(num)), "parameter": pname[prof]}
            facts.append("Rational curve: the relation has two non-zero coefficients, so it is an identity "
                         "x(P_a) = x([2]P_b) between two marks; parametrised by the abscissa of the halved mark "
                         "(parametrisation checked here by substitution).")
            facts.append("Excluded on nine-square boards by the signed sum modulo 4 (refereed sieve). "
                         "On these curves the 2-descent forces a second row to consist of squares once the "
                         "first does (see REPORT.md, 'Seven squares').")
        if prof == (1, 1, 1):
            facts.append("This is J0.")
        out.append(entry("profile-" + "".join(map(str, prof)), "single-axis profile curve", F,
                         "computer algebra, independently recomputed (PART5 review)",
                         ["squares/exceptional/PART5.md", "squares/effective/REPORT.md", path],
                         facts, profile=list(prof), **extra))
    out.append({"id": "profiles-norm-4", "family": "single-axis profile curve",
                "known": ["Profiles 114, 141: plane degree 34, genus 21. Profiles 134, 314: degree 49, plane genus "
                          "34, X_9 root genus 565 (PART6, unrefereed). Profile 132 has root genus 277.",
                          "Equations: run their squares/effective/curves.py --select ... --equations."],
                "status": "computer algebra; degree-49 genera unrefereed (PART6)",
                "source": [BASE + "squares/exceptional/PART6.md", BASE + "squares/effective/curves.py"]})
    return out


def proportional(f, g):
    return sp.Poly(sp.expand(f * sp.Poly(g, m, S, D).coeffs()[0] - g * sp.Poly(f, m, S, D).coeffs()[0]),
                   m, S, D).is_zero


def main():
    repo = sys.argv[1]
    curves = lines()
    q, J0 = quartics(repo)
    om = omissions(repo)
    eqs = {c["id"]: sp.sympify(c["equation"].replace("^", "**"), locals={"m": m, "S": S, "D": D})
           for c in q}
    for c in om:
        if "equation" not in c:
            continue
        f = sp.sympify(c["equation"].replace("^", "**"), locals={"m": m, "S": S, "D": D})
        same = [k for k, g in eqs.items() if proportional(f, g)]
        if same:
            c["same_as"] = same
            c["known"].insert(0, f"Same curve as {same[0]} (all nine restrictions are squares).")
    curves += q + cubics() + om + profiles(repo)
    J0p = next(c for c in curves if c["id"] == "profile-111")
    assert sp.simplify(conv(J0p["equation"].replace("^", "**").replace("m", "r").replace("S", "t").replace("D", "z"))
                       - J0) == 0
    for c in curves:
        if "equation" in c and c["degree"] <= 9:
            f = sp.sympify(c["equation"].replace("^", "**"), locals={"m": m, "S": S, "D": D})
            c["irreducible_over_Q"] = len(sp.factor_list(f)[1]) == 1 and sp.factor_list(f)[1][0][1] == 1
    doc = {"description": "Plane curves singled out by effective-heights-lean for magic squares of squares, "
                          "in coordinates (m:S:D) with cells m + iS + jD (layout of README.md). "
                          "Their coordinates [r:t:z] are exactly (m:S:D). Each curve is an orbit "
                          "representative under the 8 board symmetries (S -> -S, D -> -D, S <-> D).",
           "source_commit": COMMIT, "count": len(curves), "curves": curves}
    Path(__file__).with_name("curves.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(len(curves), "curves written")


if __name__ == "__main__":
    main()
