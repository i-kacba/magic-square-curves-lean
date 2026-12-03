"""Lifts of the web's rational leaves (Carlson's 15 lines and the conics Gamma_+-) to the seven- and
eight-square surfaces X_A (A = the cells required to be squares), one configuration per board orbit.

For a plane curve Gamma that is not a branch line of X_A, with birational parametrisation phi: P^1 -> Gamma,
the preimage splits into 2^(|A|-1-r) components, each a (Z/2)^r-cover of P^1 branched at b points, of genus
1 + 2^(r-2)(b-4) (Lemma 6.1 with the cells of A; cross-checked by Kani-Rosen).  For Gamma = L_c with c in A,
the cells of A other than c and 2^(|A|-2-r) components.  For curves defined over Q (S = 0, D = 0, Gamma_+-, the
cell lines) we also report the constant square classes: an even subset T whose product of cell forms is a
constant c_T times a square on Gamma; if some c_T is not a rational square, the components are defined only
over Q(sqrt c_T) and are permuted by Galois, so they carry no rational point off the locus where a cell form
vanishes.  Exact.  Run: python3 -B v7_lifts_7_8.py  (about a minute).
"""
from itertools import combinations

import sympy as sp

from common import CELLS, CENTRE, ell
from v6_trivial_character import board_orbits

s0, s1 = sp.symbols("s0 s1")
r3 = sp.sqrt(3)


def sqclass(c):
    """Square-free representative of the class of the rational c in Q*/Q*^2."""
    n = c.p * c.q
    out = -1 if n < 0 else 1
    for p_, e in sp.factorint(abs(n)).items():
        if e % 2:
            out *= p_
    return out


def f2rank(vecs):
    basis = []
    for v in vecs:
        r = int("".join(str(x) for x in v), 2) if v else 0
        for bb in basis:
            r = min(r, r ^ bb)
        if r:
            basis.append(r)
    return len(basis)


CURVES = [("S=0", (s0, 0, s1), None), ("D=0", (s0, s1, 0), None)]
for rho in (1, -1):
    for tau in (1, -1):
        CURVES.append((f"S{'+' if tau == 1 else '-'}D={'' if rho == 1 else '-'}sqrt3*m", (s0, s1, tau * (rho * r3 * s0 - s1)), r3))
CURVES.append(("Gamma_+", (2 * (s1**2 - s1 * s0 + s0**2), 2 * s1**2 - 2 * s0 * s1 - s0**2, s1**2 - 4 * s0 * s1 + s0**2), None))
CURVES.append(("Gamma_-", (2 * (s1**2 + s1 * s0 + s0**2), 2 * s1**2 + 2 * s0 * s1 - s0**2, -(s1**2 + 4 * s0 * s1 + s0**2)), None))
for c in CELLS:
    ns = sp.Matrix([[1, c[0], c[1]]]).nullspace()
    CURVES.append((f"cell{c}", tuple(sp.expand(ns[0][k] * s0 + ns[1][k] * s1) for k in range(3)), None))


def analyse(A, name, x, ext):
    on_cell = name.startswith("cell")
    cells = list(A)
    if on_cell:
        c_line = eval(name[4:])
        if c_line in A:
            cells = [c for c in A if c != c_line]
    n = len(cells)
    kw = {"extension": ext} if ext is not None else {}
    forms = {c: sp.expand(ell(c, x)) for c in cells}
    assert all(f != 0 for f in forms.values())
    mult = {}
    consts = {}
    for c in cells:
        cst, facs = sp.factor_list(forms[c], s0, s1, **kw)
        lc = cst
        for g, e in facs:
            Pg = sp.Poly(g, s0, s1)
            lcg = Pg.LC()
            lc *= lcg**e
            g = sp.expand(g / lcg)
            mult.setdefault(g, {})[c] = mult.setdefault(g, {}).get(c, 0) + e
        consts[c] = lc
    branch = []
    for g, d in mult.items():
        v = [d.get(c, 0) % 2 for c in cells]
        if any(v):
            assert not all(v)
            branch.append((sp.Poly(g, s0, s1).total_degree(), v))
    b = sum(deg for deg, _ in branch)
    r = f2rank([v for _, v in branch] + [[1] * n]) - 1
    genus = 1 + sp.Rational(2) ** (r - 2) * (b - 4)
    comps = 2 ** (n - 1 - r)
    # Kani-Rosen cross-check and constant square classes of the kernel
    sigs = {}
    bad_consts = set()
    for k in range(0, n + 1, 2):
        for T in combinations(range(n), k):
            sig = tuple(sum(v[i] for i in T) % 2 for (_, v) in branch)
            if any(sig):
                if sig not in sigs:
                    nodd = sum(deg for ((deg, _), bit) in zip(branch, sig) if bit)
                    sigs[sig] = (nodd - 2) // 2
            elif ext is None and k > 0:
                cT = sp.Rational(sp.prod([consts[cells[i]] for i in T]))
                d = sqclass(cT)
                if d != 1:
                    bad_consts.add(d)
    assert len(sigs) == 2**r - 1 and sum(sigs.values()) == genus
    return b, r, int(genus), comps, sorted(str(c) for c in bad_consts)


rows = []
for k in (8, 7):
    for A in board_orbits(k):
        released = sorted(set(CELLS) - set(A))
        for name, x, ext in CURVES:
            b, r, g, comps, bad = analyse(A, name, x, ext)
            rows.append((k, released, name, b, r, g, comps, bad))

print("Lifts of the 17 rational leaves of the web (15 lines, Gamma_+-) to X_A, |A| = 8 and 7")
print("(k, released cells, curve: b, r, genus, components, non-square constant classes => not defined over Q)")
for (k, rel, name, b, r, g, comps, bad) in rows:
    flag = "  <-- genus <= 1" if g <= 1 else ""
    qn = f", needs sqrt of {bad}" if bad else (", components over Q" if "sqrt3" not in name else ", line not over Q")
    print(f"k={k} released={rel} {name}: b={b} r={r} genus={g} comps={comps}{qn}{flag}")
print("v7_lifts_7_8: done")
