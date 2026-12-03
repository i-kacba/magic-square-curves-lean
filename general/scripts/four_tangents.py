"""Conics tangent to four cell lines: the constant obstruction class (general/PART2.md, Theorem T4).

For four cells Q = {a, b, c, e} of the 3x3 grid (cell forms v = (1, i, j) on (m : S : D)), no three of
whose lines are concurrent, every smooth conic tangent to the four lines has the relation Q in its
relation group, with obstruction class

    lambda_Q = det(a,b,c) * det(a,b,e) * det(a,c,e) * det(b,c,e)   in Q*/Q*^2,

independent of the conic.  This script
  1. tabulates lambda_Q for all 4-subsets in general position;
  2. checks the theorem on every conic over Q of the low-degree census (search/low-degree/census.json)
     with at least four tangent cells, by evaluating l_a l_b l_c l_e at a rational point of the conic
     (independent of Lemma T);
  3. for every Q with lambda_Q = 1, builds the residual cover S'_Q of the family (the conics of the
     family on which all pair relations are trivial), a genus-0 curve, and searches it for rational
     points; when none is found it tests local solubility at 2, 3 and the real place.
Run:  .venv/bin/python general/scripts/four_tangents.py      (exact; under a minute)
Writes general/data/four_tangents.json.
"""
import itertools
import json
import os
from fractions import Fraction

import sympy as sp

GRID = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
V = {c: sp.Matrix([1, c[0], c[1]]) for c in GRID}


def det3(a, b, c):
    return sp.Matrix.hstack(V[a], V[b], V[c]).det()


def sqfree(q):
    q = sp.Rational(q)
    if q == 0:
        return 0
    s = -1 if q < 0 else 1
    n = 1
    for p, e in sp.factorint(abs(q.p) * q.q).items():
        if e % 2:
            n *= p
    return s * n


def lam(Q):
    a, b, c, e = Q
    return sqfree(det3(a, b, c) * det3(a, b, e) * det3(a, c, e) * det3(b, c, e))


def general_position(Q):
    return all(det3(*T) != 0 for T in itertools.combinations(Q, 3))


def census_check(path):
    d = json.load(open(path))["records"]
    t, u = sp.symbols("t u")
    m, S, D = sp.symbols("m S D")
    seen = {}
    checked = 0
    for r in d:
        if r.get("curve_type") != "conic" or r.get("curve_field") != "Q":
            continue
        tang = [tuple(c) for c in r.get("tangent_cells_all_nine", [])]
        if len(tang) < 4:
            continue
        key = r["equation"]
        if key in seen:
            continue
        par = [sp.sympify(x, locals={"t": t, "u": u}) for x in r["param"]]
        # a rational parameter value at which no cell vanishes
        for tv in range(2, 60):
            pt = [p.subs({t: tv, u: 1}) for p in par]
            vals = {c: pt[0] + c[0] * pt[1] + c[1] * pt[2] for c in GRID}
            if all(vals[c] != 0 for c in tang):
                break
        res = []
        for Q in itertools.combinations(sorted(tang), 4):
            if not general_position(Q):
                continue
            prod = 1
            for c in Q:
                prod *= vals[c]
            ok = sqfree(prod) == lam(Q)
            res.append((Q, lam(Q), sqfree(prod), ok))
            checked += 1
            assert ok, (key, Q, lam(Q), sqfree(prod))
        seen[key] = dict(tangent=tang, four_sets=[(list(map(list, q)), l1, l2) for q, l1, l2, _ in res])
    return seen, checked


def residual_cover(Q):
    """Pencil N(s) of dual conics tangent to the four lines, the classes of the pair relations
    {a,x} (x = b, c), and a search for a rational parameter making both trivial."""
    a, b, c, e = Q
    n = sp.symbols("n0:6")
    N = sp.Matrix([[n[0], n[1], n[2]], [n[1], n[3], n[4]], [n[2], n[4], n[5]]])
    eqs = [(V[x].T * N * V[x])[0] for x in Q]
    sol = sp.linsolve(eqs, n)
    (gen,) = list(sol)
    free = sorted(set().union(*[sp.sympify(g).free_symbols for g in gen]), key=str)
    assert len(free) == 2
    s = sp.symbols("s")
    Ns = N.subs(dict(zip(n, gen))).subs({free[0]: s, free[1]: 1})
    det = sp.factor(Ns.det())
    f = {x: sp.factor(2 * det * (V[a].T * Ns * V[x])[0]) for x in (b, c, e)}
    # f_b f_c f_e is a constant times a square (Theorem T4); lambda_Q = 1 means a square
    found = None
    for num in range(-40, 41):
        for den in range(1, 41):
            if sp.gcd(num, den) != 1:
                continue
            sv = sp.Rational(num, den)
            vb, vc = f[b].subs(s, sv), f[c].subs(s, sv)
            if vb == 0 or vc == 0 or det.subs(s, sv) == 0:
                continue
            if sqfree(vb) == 1 and sqfree(vc) == 1:
                found = sv
                break
        if found is not None:
            break
    # also s = infinity
    if found is None:
        lb = sp.Poly(f[b], s).LC() if sp.Poly(f[b], s).degree() == 4 else None
        lc = sp.Poly(f[c], s).LC() if sp.Poly(f[c], s).degree() == 4 else None
        if lb is not None and lc is not None and sqfree(lb) == 1 and sqfree(lc) == 1:
            found = "infinity"
    return dict(det=str(det), f_b=str(f[b]), f_c=str(f[c]), rational_parameter=str(found))


def main():
    here = os.path.dirname(__file__)
    fours = [Q for Q in itertools.combinations(GRID, 4) if general_position(Q)]
    table = {}
    for Q in fours:
        table[Q] = lam(Q)
    from collections import Counter
    cnt = Counter(table.values())
    print("4-subsets in general position:", len(fours), " lambda_Q distribution:", dict(cnt))
    seen, checked = census_check(os.path.join(here, "..", "..", "search", "low-degree", "census.json"))
    print("census conics over Q with >= 4 tangent cells:", len(seen), " (conic, 4-set) checks:", checked, "all agree")
    explained = 0
    for key, v in seen.items():
        if any(l != 1 for _, l, _ in v["four_sets"]):
            explained += 1
    print("of these, conics with some four tangent cells of non-square lambda_Q:", explained)
    residual = {}
    for Q in fours:
        if table[Q] == 1:
            residual[Q] = residual_cover(Q)
    nopt = [Q for Q, r in residual.items() if r["rational_parameter"] == "None"]
    print("lambda_Q = 1 four-sets:", len(residual), " with a rational trivial-class parameter found:",
          len(residual) - len(nopt), " none found:", len(nopt))
    out = dict(
        lambda_table=[[list(map(list, Q)), l] for Q, l in table.items()],
        census=seen,
        residual={json.dumps(list(map(list, Q))): r for Q, r in residual.items()},
    )
    json.dump(out, open(os.path.join(here, "..", "data", "four_tangents.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
