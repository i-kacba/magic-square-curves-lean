"""Generate MagicSquareCurves/ConicCensus.lean from search/low-degree/census_conics.json.

For every record with |A| >= 7 and a lift of genus <= 1 (one record per orbit of (conic, A) under
the board symmetries), pick a relation `prod_{c in T} l_c = kappa * square` with kappa not a
rational square, find the square root H as a form in (m, S, D) from the parametrisation of the
conic, and the cofactor R with

    prod_{c in T} l_c - kappa * H^2 = R * Q        (Q the conic),

an identity that Lean checks with `linear_combination`. Run from the repository root:

    .venv/bin/python -I scripts/gen_conic_census.py
"""
import json
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "search/low-degree/census_conics.json"
OUT = ROOT / "MagicSquareCurves/ConicCensus.lean"

m, S, D, t, u = sp.symbols("m S D t u")
NONSQUARES = {-1, -2, -3, -6, 2, 3, 6}
SYMS = {"m": m, "S": S, "D": D, "t": t, "u": u}

# board cell (row, col) of the grid point (i, j); entry m + i S + j D
COEFF = {(0, 0): (1, 0), (0, 1): (-1, -1), (0, 2): (0, 1), (1, 0): (-1, 1), (1, 1): (0, 0),
         (1, 2): (1, -1), (2, 0): (0, -1), (2, 1): (1, 1), (2, 2): (-1, 0)}
CELL = {v: k for k, v in COEFF.items()}


def form(ij):
    i, j = ij
    return m + i * S + j * D


def sqfree(n):
    s, n = (1 if n > 0 else -1), abs(n)
    r, p = 1, 2
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
        if n % p == 0:
            r *= p
            n //= p
        p += 1
    return s * r * n


def poly_sqrt(f):
    """g with g^2 = f in Q[t, u], or None."""
    c, facs = sp.factor_list(sp.expand(f), t, u)
    if any(e % 2 for _, e in facs):
        return None
    r = sp.sqrt(sp.Rational(c))
    if not r.is_rational:
        return None
    g = r
    for q, e in facs:
        g *= q ** (e // 2)
    return sp.expand(g)


def monomials(deg):
    return [m**a * S**b * D**(deg - a - b) for a in range(deg + 1) for b in range(deg + 1 - a)]


def solve_H(param, g, deg):
    mons = monomials(deg)
    cs = sp.symbols(f"h0:{len(mons)}")
    H = sum(c * mon for c, mon in zip(cs, mons))
    sub = sp.expand(H.subs({m: param[0], S: param[1], D: param[2]}, simultaneous=True) - g)
    eqs = sp.Poly(sub, t, u).coeffs()
    sol = sp.solve(eqs, cs, dict=True)
    assert sol, "no H"
    H = H.subs(sol[0]).subs({c: 0 for c in cs})
    return sp.expand(H)


def lean(e):
    s = sp.sstr(sp.expand(e), order="grlex")
    return s.replace("**", "^")


def cell_lean(c):
    return f"({c[0]}, {c[1]})"


def main():
    data = json.loads(SRC.read_text())
    recs = [r for r in data["records"] if r["k"] >= 7 and r["genus"] <= 1]
    out = []
    names = []
    for n, r in enumerate(recs, 1):
        Q = sp.sympify(r["curve"]["equation"].split("=")[0], locals=SYMS)
        param = [sp.sympify(p, locals=SYMS) for p in r["curve"]["param"]]
        assert sp.expand(Q.subs({m: param[0], S: param[1], D: param[2]}, simultaneous=True)) == 0
        A = [tuple(c) for c in r["cells"]]
        assert r["degenerate"] == []
        chosen = None
        for rel in r["relations"]:
            kappa = sqfree(int(rel["kappa"]))
            if kappa in NONSQUARES:
                chosen = (rel, kappa)
                break
        assert chosen, f"record {n}: no non-square relation"
        rel, kappa = chosen
        T = [tuple(c) for c in rel["cells"]]
        assert all(c in A for c in T)
        prod = sp.Mul(*[form(c) for c in T])
        P = sp.expand(prod.subs({m: param[0], S: param[1], D: param[2]}, simultaneous=True))
        g = poly_sqrt(P / kappa)
        assert g is not None, f"record {n}: not kappa times a square"
        H = solve_H(param, g, len(T) // 2)
        R, rem = sp.div(sp.expand(prod - kappa * H**2), Q, m, S, D)
        assert rem == 0, f"record {n}: remainder {rem}"
        board = sorted(CELL[c] for c in A)
        Tb = [CELL[c] for c in T]
        released = sorted(set(COEFF) - set(CELL[c] for c in A))
        released_ij = ", ".join(f"({COEFF[c][0]}, {COEFF[c][1]})" for c in released)
        T_ij = ", ".join(f"({c[0]}, {c[1]})" for c in T)
        name = f"conicRecord_{n:02d}"
        names.append(name)
        cells_lean = "{" + ", ".join(cell_lean(c) for c in board) + "}"
        lemmas = ", ".join(f"square_{c[0]}{c[1]}" for c in sorted(set(Tb)))
        out.append(f"""/-- Record {n}: the conic `{lean(Q)} = 0` with {r['k']} cells (released grid points
{released_ij}), lift of genus {r['genus']}. Along it the product of the cells at grid points
{T_ij} is `{kappa}` times the square of `{lean(H)}`. -/
theorem {name} : ConicObstructs (fun m S D => {lean(Q)}) {cells_lean} :=
  fun m S D hC hsq => product_obstruction [{", ".join(cell_lean(c) for c in Tb)}] (by decide)
    (κ := {kappa}) (by decide) (H := {lean(H)})
    (by beta_reduce at hC
        simp only [List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, {lemmas}]
        push_cast
        linear_combination ({lean(R)}) * hC) hsq
""")
    records = ",\n   ".join(
        f"⟨fun m S D => {lean(sp.sympify(r['curve']['equation'].split('=')[0], locals=SYMS))}, "
        + "{" + ", ".join(cell_lean(CELL[tuple(c)]) for c in sorted(map(tuple, r['cells']),
                                                                    key=lambda ij: CELL[ij])) + "}⟩"
        for r in recs)
    proof = "fun _ h => nomatch h"
    for name in reversed(names):
        proof = f"List.forall_mem_cons.mpr ⟨{name},\n    {proof}⟩"
    header = f"""-- Generated by scripts/gen_conic_census.py from search/low-degree/census_conics.json.
-- Do not edit by hand; rerun the script instead.
import MagicSquareCurves.SquareClass

/-!
# The conic census: square-class obstructions

Source: `search/low-degree/REPORT.md`, Theorem K, and `SQUARE-CLASSES.md` (`census_conics.json`).
The census lists the smooth rational conics `Q = 0` and sets `A` of at least seven cells whose
lift has genus at most one: {len(recs)} records, one per orbit of (conic, cell set) under the board
symmetries. **That list and the genus computation are computer algebra, not formalised here.**
For each record Lean checks a `κ`-identity: a product of cells of `A` minus `κ H²` is a multiple
of `Q`, with `κ ∈ {{-1, ±2, ±3, 6}}` not a rational square. Hence (`conicCensus_obstruction`) a
rational board on the conic whose cells in `A` are rational squares is degenerate. The statements
are for the listed representative of each orbit; their symmetric images are not restated.
-/

namespace MagicSquareCurves

/-- On the curve `Q = 0`, a rational board whose cells in `A` are rational squares is
degenerate. -/
def ConicObstructs (Q : ℚ → ℚ → ℚ → ℚ) (A : Finset Cell) : Prop :=
  ∀ m S D : ℚ, Q m S D = 0 → (∀ c ∈ A, IsSquare (square m S D c)) → IsDegenerate (square m S D)

"""
    footer = f"""
/-- The {len(recs)} census records: conic and cell set. -/
def conicCensus : List ((ℚ → ℚ → ℚ → ℚ) × Finset Cell) :=
  [{records}]

/-- **Conic census obstruction.** For every record of the census, a rational board on the conic
whose cells in the record's set are rational squares is degenerate. -/
theorem conicCensus_obstruction : ∀ r ∈ conicCensus, ConicObstructs r.1 r.2 :=
  {proof}

theorem conicCensus_length : conicCensus.length = {len(recs)} := rfl

end MagicSquareCurves
"""
    OUT.write_text(header + "\n".join(out) + footer)
    print(f"wrote {OUT.relative_to(ROOT)}: {len(recs)} records", file=sys.stderr)


if __name__ == "__main__":
    main()
