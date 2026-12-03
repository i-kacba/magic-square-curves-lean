"""Check of Carlson's section 6: Lemma 6.1 applied to the curves of Proposition 6.2 / Table 1.

For a rational plane curve Gamma (not a cell line) with birational parametrisation phi: P^1 -> Gamma, the
preimage in V splits into 2^(8-r) components, each a (Z/2)^r-cover of P^1 branched at b points, of genus
1 + 2^(r-2)(b-4).  We recompute b and r from the factorisation of the pulled-back cell forms, and
cross-check the genus independently by Kani-Rosen: g = sum over the 2^r - 1 quadratic subcovers y^2 = f_T
of (#odd points of f_T - 2)/2.  Cell lines: the eight other forms, 2^(7-r) components.
Extra rows (not used by the proof): S = +-D, S = +-2D, D = +-2S, compared with Auel-Singer Prop. 3.1.
Exact.  Run: python3 -B v4_genera.py  (a few seconds).
"""
from itertools import combinations

import sympy as sp

from common import CELLS, CENTRE, ell

s0, s1 = sp.symbols("s0 s1")
r3 = sp.sqrt(3)
out = []
pr = out.append


def f2rank(vecs, n):
    rows = [int("".join(str(x) for x in v), 2) for v in vecs]
    basis = []
    for r in rows:
        for bb in basis:
            r = min(r, r ^ bb)
        if r:
            basis.append(r)
    return len(basis)


def analyse(name, xpar, ext=None, exclude=None):
    """xpar: (m, S, D) as binary forms in s0, s1."""
    cells = [c for c in CELLS if c != exclude]
    n = len(cells)
    kw = {"extension": ext} if ext is not None else {}
    mult = {}  # normalised irreducible factor -> {cell: multiplicity}
    for c in cells:
        f = sp.expand(ell(c, xpar))
        assert f != 0, (name, c)
        _, facs = sp.factor_list(f, s0, s1, **kw)
        for g, e in facs:
            if not g.has(s0) and not g.has(s1):
                continue
            Pg = sp.Poly(g, s0, s1)
            g = sp.expand(g / Pg.LC())  # monic in the lex-leading monomial
            mult.setdefault(g, {})[c] = mult.setdefault(g, {}).get(c, 0) + e
    pts = []
    for g, d in mult.items():
        deg = sp.Poly(g, s0, s1).total_degree()
        v = [d.get(c, 0) % 2 for c in cells]
        pts.append((g, deg, v, d))
    branch = [(g, deg, v) for (g, deg, v, _) in pts if any(v)]
    assert all(not all(v) for (_, _, v) in branch)
    b = sum(deg for (_, deg, _) in branch)
    one = [1] * n
    r = f2rank([v for (_, _, v) in branch] + [one], n) - 1
    genus = 1 + sp.Rational(2) ** (r - 2) * (b - 4)
    comps = 2 ** (n - 1 - r)
    # Kani-Rosen cross-check over all even subsets T of the cell set
    sigs = {}
    for k in range(0, n + 1, 2):
        for T in combinations(range(n), k):
            sig = tuple(sum(v[i] for i in T) % 2 for (_, _, v) in branch)
            if any(sig) and sig not in sigs:
                nodd = sum(deg for ((_, deg, _), bit) in zip(branch, sig) if bit)
                assert nodd % 2 == 0
                sigs[sig] = (nodd - 2) // 2
    assert len(sigs) == 2**r - 1
    g_kr = sum(sigs.values())
    assert g_kr == genus, (name, g_kr, genus)
    supports = []
    for (g, deg, v, d) in pts:
        if any(v):
            supports.append((str(g), deg, sorted(c for c, e in d.items() if e % 2)))
    pr(f"{name}: b={b}, r={r}, genus={genus} (Kani-Rosen: {g_kr}), components={comps}")
    for sup in supports:
        pr(f"    point(s) {sup[0]} = 0 (x{sup[1]}): odd cells {sup[2]}")
    even = [(str(g), deg, sorted(d.items())) for (g, deg, v, d) in pts if not any(v)]
    if even:
        pr(f"    even-order contacts (no branching): {even}")
    return {"b": b, "r": r, "genus": int(genus), "components": comps, "supports": supports}


res = {}
res["S=0"] = analyse("S = 0", (s0, 0, s1))
res["D=0"] = analyse("D = 0", (s0, s1, 0))
for rho in (1, -1):
    for tau in (1, -1):
        nm = f"S {'+' if tau == 1 else '-'} D = {'+' if rho == 1 else '-'}sqrt3 m"
        res[nm] = analyse(nm, (s0, s1, tau * (rho * r3 * s0 - s1)), ext=r3)
# Gamma_+- : parametrisations from v3_web.py, homogenised
gp = (2 * (s1**2 - s1 * s0 + s0**2), 2 * s1**2 - 2 * s0 * s1 - s0**2, s1**2 - 4 * s0 * s1 + s0**2)
gm = (2 * (s1**2 + s1 * s0 + s0**2), 2 * s1**2 + 2 * s0 * s1 - s0**2, -(s1**2 + 4 * s0 * s1 + s0**2))
for (nm, x, sg) in (("Gamma_+", gp, 1), ("Gamma_-", gm, -1)):
    assert sp.expand(4 * (x[1] ** 2 - sg * x[1] * x[2] + x[2] ** 2) - 3 * x[0] ** 2) == 0
    res[nm] = analyse(nm, x)
# the nine cell lines (Lemma 6.1, second part)
for c in CELLS:
    # two points on l_c = 0
    i, j = c
    pts2 = [v for v in [(0, j, -i), (i, -1, 0) if i != 0 else (j, 0, -1), (j, 0, -1) if j != 0 else (-1, 0, 0) if False else (0, 1, 0)] if (v[0] + i * v[1] + j * v[2] == 0 and any(v))]
    # robust choice: nullspace basis of (1, i, j)
    ns = sp.Matrix([[1, i, j]]).nullspace()
    x = tuple(sp.expand(ns[0][k] * s0 + ns[1][k] * s1) for k in range(3))
    res[f"cell {c}"] = analyse(f"cell line {c}", x, exclude=c)
# extra rows for comparison with Auel-Singer Prop. 3.1 (Z5: S = +-D, Z7: S = +-2D, D = +-2S)
for nm, x in (("S = D", (s0, s1, s1)), ("S = -D", (s0, s1, -s1)), ("S = 2D", (s0, 2 * s1, s1)), ("D = 2S", (s0, s1, 2 * s1))):
    res[nm] = analyse(nm + " [extra]", x)

# summary checks against Table 1
assert res["S=0"]["genus"] == 0 and res["S=0"]["components"] == 64 and res["D=0"]["components"] == 64
assert all(res[k]["genus"] == 49 and res[k]["components"] == 4 for k in res if "sqrt3" in k)
assert res["Gamma_+"]["genus"] == 5 and res["Gamma_+"]["components"] == 32 and res["Gamma_-"]["genus"] == 5
for c in CELLS:
    g = res[f"cell {c}"]
    exp = (1, 16) if c == CENTRE else (17, 4) if 0 in c else (5, 8)
    assert (g["genus"], g["components"]) == exp, (c, g)
assert (res["S = D"]["genus"], res["S = D"]["components"]) == (5, 16)
assert (res["S = 2D"]["genus"], res["S = 2D"]["components"]) == (49, 4)
pr("Table 1 / Proposition 6.2 reproduced; extra rows: S = +-D gives 2 x 16 = 32 curves of genus 5 (AS Z5), "
   "S = +-2D, D = +-2S give 4 x 4 = 16 curves of genus 49 (AS Z7)")

if __name__ == "__main__":
    print("\n".join(out))
    print("v4_genera: all assertions passed")
