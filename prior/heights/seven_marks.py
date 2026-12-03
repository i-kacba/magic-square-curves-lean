#!/usr/bin/env python3
"""The two-axis elliptic model of effective-heights-lean on seven-square boards.

Cells are (i, j) in {-1,0,1}^2 with value m + i*S + j*D (layout of the README).
A collinear triple of cells (one of the 8 lines of the 3x3 grid) consisting of
squares gives a rational double (Robertson's halving) on a congruent-number twist:
  row i (i fixed):     x = m + i*S on y^2 = x^3 - D^2 x        (D-axis mark P_i)
  column j (j fixed):  x = m + j*D on y^2 = x^3 - S^2 x        (S-axis mark Q_j)
  diagonal i = j:      x = m       on y^2 = x^3 - (S+D)^2 x    (diagonal mark R_+)
  diagonal i = -j:     x = m       on y^2 = x^3 - (S-D)^2 x    (diagonal mark R_-)

Part 1 (exact): the 8 orbits of omitted pairs under the board group and the
marks that survive. Part 2: the known Bremner-Sallows square; heights are
PARI floating point (exploration), ranks are PARI ellrank bounds. Part 3
(exact): the rational profile curve (0,1,2) carries the six-square family
"rows i = 0 and i = 1"; the seventh-cell lifts have genus 7.

Run from the repository root:
  nice -n 19 .venv/bin/python -B prior/heights/seven_marks.py
"""
from itertools import combinations, product
from math import isqrt

CELLS = list(product((-1, 0, 1), repeat=2))
LINES = {f"P{i}": [(i, j) for j in (-1, 0, 1)] for i in (-1, 0, 1)}
LINES |= {f"Q{j}": [(i, j) for i in (-1, 0, 1)] for j in (-1, 0, 1)}
LINES |= {"R+": [(k, k) for k in (-1, 0, 1)], "R-": [(k, -k) for k in (-1, 0, 1)]}
POSITION = {(1, 0): "top-left", (-1, -1): "top-middle", (0, 1): "top-right",
            (-1, 1): "middle-left", (0, 0): "centre", (1, -1): "middle-right",
            (0, -1): "bottom-left", (1, 1): "bottom-middle", (-1, 0): "bottom-right"}


def symmetries():
    """The 8 board symmetries act on (i, j) as the dihedral group of the grid."""
    out = []
    for swap in (False, True):
        for si, sj in product((1, -1), repeat=2):
            out.append(lambda c, swap=swap, si=si, sj=sj:
                       ((sj * c[1], si * c[0]) if swap else (si * c[0], sj * c[1])))
    return out


def part1():
    G = symmetries()
    seen, orbits = set(), []
    for pair in combinations(CELLS, 2):
        if frozenset(pair) in seen:
            continue
        orbit = {frozenset(g(c) for c in pair) for g in G}
        seen |= orbit
        orbits.append((sorted(pair), len(orbit)))
    assert len(orbits) == 8 and sum(n for _, n in orbits) == 36
    print("omitted cells (i,j) | magic positions | orbit size | surviving marks")
    for pair, n in orbits:
        alive = [name for name, cells in LINES.items() if not set(cells) & set(pair)]
        assert not ({"P-1", "P0", "P1"} <= set(alive) or {"Q-1", "Q0", "Q1"} <= set(alive))
        print(pair, "|", ", ".join(POSITION[c] for c in pair), "|", n, "|", " ".join(alive))


def part2():
    import cypari2
    pari = cypari2.Pari()
    m, S, D = 425**2, -41496, 138600
    val = {(i, j): m + i * S + j * D for i, j in CELLS}
    sq = {c for c, v in val.items() if v > 0 and isqrt(v) ** 2 == v}
    assert len(sq) == 7 and len(set(val.values())) == 9
    assert [[val[(1, 0)], val[(-1, -1)], val[(0, 1)]], [val[(-1, 1)], val[(0, 0)], val[(1, -1)]],
            [val[(0, -1)], val[(1, 1)], val[(-1, 0)]]] == [[373**2, 289**2, 565**2],
                                                           [360721, 425**2, 23**2],
                                                           [205**2, 527**2, 222121]]
    print("Bremner-Sallows: m, S, D =", m, S, D, "; non-square cells:", sorted(set(CELLS) - sq))
    step = {"P": D, "Q": S, "R+": S + D, "R-": S - D}
    marks = {}
    for name, cells in LINES.items():
        if not set(cells) <= sq:
            continue
        st = step[name] if name[0] == "R" else step[name[0]]
        x = m + int(name[1:]) * S if name[0] == "P" else (m + int(name[1:]) * D if name[0] == "Q" else m)
        y = isqrt(x * (x * x - st * st))
        assert y * y == x * (x * x - st * st)
        marks[name] = (st, x, y)
        E = pari.ellinit([0, 0, 0, -st * st, 0])
        print(f"  {name}: step {st}, squarefree class {pari.core(abs(st))}, x = {x}, "
              f"PARI ellheight = {float(pari.ellheight(E, [x, y])):.6f}")
    E = pari.ellinit([0, 0, 0, -D * D, 0])
    G = pari.ellheightmatrix(E, [[marks[k][1], marks[k][2]] for k in ("P0", "P1")])
    print("  PARI height matrix of P0, P1 on E_D:", [[round(float(v), 6) for v in row] for row in G],
          "determinant", round(float(pari.matdet(G)), 6))
    for n in sorted({int(pari.core(abs(st))) for st, _, _ in marks.values()}):
        r = pari.ellrank(pari.ellinit([0, 0, 0, -n * n, 0]))
        print(f"  ellrank y^2 = x^3 - {n}^2 x: bounds [{r[0]}, {r[1]}]")


def part3():
    import sympy as sp
    x = sp.symbols("x")
    m = (x**2 + 1)**2
    D = 4 * x * (x**2 - 1)
    S = 4 * x**2 * (x**2 - 1) - m          # profile (0,1,2): m/D = x([2]P) with x(P) = (m+S)/D = x
    dbl = (x**2 + 1)**2 / (4 * x * (x**2 - 1))
    assert sp.simplify(m / D - dbl.subs(x, (m + S) / D)) == 0
    for j in (-1, 0, 1):                    # row i = 0 consists of squares identically
        root = x**2 + 1 if j == 0 else x**2 + 2 * j * x - 1
        assert sp.expand(m + j * D - root**2) == 0
        assert sp.factor(m + S + j * D) == sp.factor(4 * x * (x**2 - 1) * (x + j))
    print("profile (0,1,2): row 0 = squares identically; row 1 = 4x(x^2-1)(x+j); "
          "row 1 squares <=> x(x+1), x(x-1) squares (genus 0)")
    for j in (-1, 0, 1):
        q = sp.Poly(sp.expand(m - S + j * D), x)
        assert sp.degree(sp.gcd(q, q.diff(x))) == 0          # squarefree, 4 simple roots
        assert sp.degree(sp.gcd(q, sp.Poly(x * (x**2 - 1), x))) == 0 and q.degree() == 4
        # (Z/2)^3 cover of P^1_x branched at 0, 1, -1 and the 4 roots of q, unramified at infinity
        g = 1 + 8 * (-1) + 8 * 7 // 4
        print(f"  seventh cell m - S + ({j})D = {q.as_expr()}: lift genus {g}")


def lift_genus(cells):
    """Genus of each component of the lift of a rational plane curve to the
    k-square surface of the given cells, for binary forms cells[c] in x of a
    common even degree d (homogeneous, the point at infinity included).
    Exact: odd-multiplicity supports are tracked by Q-irreducible factors."""
    import sympy as sp
    x = sp.symbols("x")
    d = {sp.Poly(f, x).degree() for f in cells.values()}
    deg = max(d)
    odd = {}
    for c, f in cells.items():
        P = sp.Poly(f, x)
        supp = {g.as_expr(): 1 for g, e in P.factor_list()[1] if e % 2}
        if (deg - P.degree()) % 2:
            supp["oo"] = 1
        odd[c] = frozenset(supp)
    blocks = set().union(*odd.values())
    size = {b: 1 if b == "oo" else sp.Poly(b, x).degree() for b in blocks}
    keys = list(cells)
    index = {q: n for n, q in enumerate(sorted(blocks, key=str))}
    basis = {}                                   # F2 rank of the ratio classes, keyed by top bit
    for c in keys[1:]:
        v = sum(1 << index[q] for q in odd[c] ^ odd[keys[0]])
        while v:
            top = v.bit_length() - 1
            if top not in basis:
                basis[top] = v
                break
            v ^= basis[top]
    k = len(basis)
    b = sum(size[q] for q in blocks if len({q in odd[c] for c in keys}) > 1)
    num = 4 - 4 * 2**k + 2**k * b                # 4 * (genus)
    assert num % 4 == 0
    return num // 4, k, b


def part4():
    import sympy as sp
    x = sp.symbols("x")
    dbl = (x**2 + 1)**2 / (4 * x * (x**2 - 1))
    params = {(0, 1, 2): (dbl, x - dbl), (0, 2, 1): (x, dbl - x), (1, 0, 2): ((dbl + x) / 2, (x - dbl) / 2)}
    for prof, (mm, ss) in params.items():
        den = sp.lcm([sp.fraction(sp.together(e))[1] for e in (mm, ss)])
        m, S, D = (sp.expand(sp.cancel(e * den)) for e in (mm, ss, sp.Integer(1)))
        val = {c: sp.expand(m + c[0] * S + c[1] * D) for c in CELLS}
        best = {}
        for size in (7, 8, 9):
            for keep in combinations(CELLS, size):
                g, k, b = lift_genus({c: val[c] for c in keep})
                if size not in best or g < best[size][0]:
                    best[size] = (g, keep, k, b)
        print(f"profile {prof}: minimum lift genus "
              + "; ".join(f"{s} squares: {best[s][0]} (cells {best[s][1]}, rank {best[s][2]}, "
                          f"{best[s][3]} branch points)" if s < 9 else f"9 squares: {best[s][0]}"
                          for s in (7, 8, 9)))


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
