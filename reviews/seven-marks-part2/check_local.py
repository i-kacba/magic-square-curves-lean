"""Verify the finite local lemma and test the rational line/conic census."""

import json
from collections import Counter
from itertools import combinations, product
from math import lcm
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
CELLS = list(product(range(-1, 2), repeat=2))


def finite_lemma():
    for p, q in ((2, 8), (3, 3)):
        squares = {x*x % q for x in range(q)}
        counts = Counter()
        for m, s, d in product(range(q), repeat=3):
            if m % p == s % p == d % p == 0:
                continue
            keep = {(i, j) for i, j in CELLS if (m+i*s+j*d) % q in squares}
            for k in (7, 8):
                for cells in combinations(CELLS, k):
                    if set(cells) <= keep:
                        assert s == d == 0 and m % q == 1
                        counts[k] += 1
        assert counts == {7: 36, 8: 9}
        print("Primitive square-valued residues modulo", q, dict(counts))
    m, s, d = 180625, -41496, 138600
    print("Bremner (m,S,D) mod 24:", (m % 24, s % 24, d % 24))
    assert (m % 24, s % 24, d % 24) == (1, 0, 0)


def integral_polys(expressions, variable):
    polys = [sp.Poly(e, variable, domain=sp.QQ) for e in expressions]
    denominator = lcm(*(int(c.q) for f in polys for c in f.all_coeffs()))
    return [f.mul_ground(denominator) for f in polys]


def valuation(number, p):
    if not number:
        return float("inf")
    exponent = 0
    while number % p == 0:
        number //= p
        exponent += 1
    return exponent


def affine_test(expressions, variable, p, e):
    polys = integral_polys(expressions, variable)
    m, s, d = polys
    if m.is_zero:
        return False
    # Bezout identity in Q[t]. Clearing denominators bounds the common p-content
    # at every integral parameter by the valuation of the resulting constant.
    a, b, g = m.gcdex(s)
    c, h, one = g.gcdex(d)
    assert one.as_expr() == 1
    bezout = integral_polys([(a*c).as_expr(), (b*c).as_expr(), h.as_expr()], variable)
    constant = sum((f*g for f, g in zip(polys, bezout)), sp.Poly(0, variable))
    assert constant.degree() == 0
    limit = valuation(int(constant.LC()), p) + e
    # Enumerate residue classes to this verified depth, pruning as soon as the
    # necessary congruences are already decided.
    todo = [(0, 0)]
    while todo:
        t, depth = todo.pop()
        vm, vs, vd = [valuation(int(f.eval(t)), p) for f in polys]
        if vm < depth and depth >= vm + e:
            if min(vs, vd) >= vm + e:
                return True
            continue
        if min(vs, vd) < depth and min(vs, vd) < vm:
            continue
        assert depth < limit
        todo.extend((t+j*p**depth, depth+1) for j in range(p))
    return False


def census():
    data = json.loads((ROOT / "search/low-degree/census.json").read_text())["records"]
    m, s, d, z = sp.symbols("m S D z")
    table = Counter()
    skipped = []
    for rec in data:
        if rec["k"] < 7 or rec["curve_field"] != "Q":
            continue
        expr = sp.sympify(rec["equation"].split("=")[0], locals={"m": m, "S": s, "D": d})
        if "param_vars" not in rec:
            constant = int(expr.subs({m: 1, s: 0, d: 0}))
            skipped.append((rec["curve_type"].split(",")[0], constant))
            continue
        t, u = sp.symbols(rec["param_vars"])
        fs = [sp.sympify(f) for f in rec["param"]]
        assert sp.expand(expr.subs(dict(zip((m, s, d), fs)), simultaneous=True)) == 0
        # A basis of binary forms of degree 1 or 2 gives the linear embedding
        # or Veronese parametrization. The latter is an isomorphism to a smooth conic.
        n = max(sp.Poly(f, t, u).total_degree() for f in fs)
        assert n in (1, 2)
        matrix = sp.Matrix([[f.coeff(t, n-j).coeff(u, j) for j in range(n+1)]
                            for f in fs])
        assert matrix.rank() == n+1
        a = [f.subs({t: z, u: 1}) for f in fs]
        good = []
        for p, e in ((2, 3), (3, 1)):
            b = [f.subs({t: 1, u: p*z}) for f in fs]
            good.append(affine_test(a, z, p, e) or affine_test(b, z, p, e))
        if all(good):
            assert rec["curve_type"] == "line" and rec["degenerate"]
            f = sp.Poly(expr, m, s, d).monic().as_expr()
            assert f in (d, s-d)
        table[rec["curve_type"], bool(rec["degenerate"]), *good] += 1
    for key, count in sorted(table.items()):
        print(key, count)
    assert sum(table.values()) == 103
    assert sum(n for (_, deg, p2, _), n in table.items() if not deg and not p2) == 74
    assert sum(n for (_, _, p2, _), n in table.items() if not p2) == 78
    assert sum(n for (_, _, p2, p3), n in table.items() if not p2 and not p3) == 68
    assert sum(n for (_, _, p2, p3), n in table.items() if p2 and p3) == 25
    assert skipped == [("quartic", 1)], skipped
    print("Additional non-parametrized record (type, F(1,0,0)):", skipped)


if __name__ == "__main__":
    finite_lemma()
    census()
