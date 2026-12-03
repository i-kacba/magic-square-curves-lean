#!/usr/bin/env python3
"""2-adic and 3-adic filter for curves carrying seven-square boards (PART2.md, section 2).

Theorem L (PART2.md): for p = 2, 3 a point (m:S:D) of P^2(Q_p) lifts to a seven-square
surface (any of the 8 configurations; also any eight-square one) with non-zero square cells
iff  m != 0 and S/m, D/m lie in 8 Z_2 (p = 2), resp. in 3 Z_3 (p = 3); and then all nine
cells are p-adic squares. So a curve can carry a rational seven-square board only if its
Q_2-points meet the ball U_2 = {|S/m|_2, |D/m|_2 <= 1/8} and its Q_3-points meet
U_3 = {|S/m|_3, |D/m|_3 <= 1/3}.

decide(param, p) decides exactly whether a rational curve, given by integral binary forms
(m(t,u), S(t,u), D(t,u)) without common zero, has a point of P^1(Q_p) mapping into U_p:
cover P^1(Z_p) by balls (t, 1), t in c + p^K Z_p, and (1, u), u in p(c + p^K Z_p), and refine
until valuations are constant on the ball. A ball on which m has a p-adic zero is refined to a
fixed depth and then discarded, which is sound: near a zero of m, |S/m| or |D/m| is large
because the forms have no common zero.

Run: nice -n 19 .venv/bin/python -B seven/marks/local_filter.py   (applies it to the census)
"""
import json
import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

import sympy as sp

E_EXP = {2: 3, 3: 1}
MAXDEPTH = 60


def vp(n, p):
    if n == 0:
        return 10**9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def integral_forms(param, names):
    t, u = sp.symbols(names)
    polys = [sp.Poly(sp.sympify(e, locals={names[0]: t, names[1]: u}), t, u) for e in param]
    den = 1
    for P in polys:
        for c in P.coeffs():
            den = den * sp.Rational(c).q // gcd(den, sp.Rational(c).q)
    polys = [sp.Poly(P.as_expr() * den, t, u) for P in polys]
    deg = max(P.total_degree() for P in polys)
    terms = [[(int(c), i, j) for (i, j), c in P.terms()] for P in polys]

    def mk(ts):
        return lambda a, b: sum(c * a ** i * b ** j for c, i, j in ts)
    return [mk(ts) for ts in terms], deg, [P.is_zero for P in polys]


def decide(forms, p):
    e = E_EXP[p]
    fm, fS, fD = forms
    # chart 1: (t, 1), t in c + p^K Z_p ; chart 2: (1, u), u in c + p^K Z_p with c in p Z_p
    stack = [(c, 1, 1) for c in range(p)] + [(p * c, 2, 2) for c in range(p)]
    while stack:
        c, K, chart = stack.pop()
        pt = (c, 1) if chart == 1 else (1, c)
        m, S, D = fm(*pt), fS(*pt), fD(*pt)
        vm = vp(m, p)
        if vm < K and K >= vm + e:
            if vp(S, p) >= vm + e and vp(D, p) >= vm + e:
                return True, pt
            continue
        if vm >= K and (vp(S, p) < K or vp(D, p) < K):
            continue          # on the whole ball v(S) or v(D) is constant and < v(m): outside U_p
        if K >= MAXDEPTH:
            raise RuntimeError("common p-adic zero of m, S, D: parametrisation has a base point")
        step = p ** K
        for r in range(p):
            stack.append((c + r * step, K + 1, chart))
    return False, None


def main():
    root = Path(__file__).resolve().parents[2]
    recs = json.load(open(root / "search/low-degree/census.json"))["records"]
    rows = []
    for r in recs:
        if r["curve_field"] != "Q" or r["k"] < 7 or "param_vars" not in r:
            continue
        forms, _, zero = integral_forms(r["param"], r["param_vars"])
        if zero[0]:                      # m identically 0: never in U_p
            ok2 = ok3 = False
        else:
            ok2, _ = decide(forms, 2)
            ok3, _ = decide(forms, 3)
        kappas = sorted({rel["kappa"] for rel in r.get("relations", [])} - {1})
        rows.append((r["k"], r["curve_type"], r["equation"], r["mask"], bool(r["degenerate"]), kappas, ok2, ok3))
    n_pass = 0
    for row in rows:
        k, ct, eq, mask, deg, kap, ok2, ok3 = row
        if ok2 and ok3:
            n_pass += 1
        print(f"k={k} {ct:5s} {mask} {'DEGEN' if deg else '     '} kappas={kap} U2:{'yes' if ok2 else 'no '} "
              f"U3:{'yes' if ok3 else 'no '}  {eq}")
    print(f"{len(rows)} curves over Q with k >= 7; pass both local tests: {n_pass}")
    # consistency with the relation constants: a non-trivial kappa that is not a 2-adic and
    # 3-adic square must force failure at 2 or 3 (non-degenerate curves)
    def is_sq_p(kappa, p):
        f = Fraction(kappa)
        num, den = f.numerator, f.denominator
        v = vp(abs(num), p) - vp(den, p)
        if v % 2:
            return False
        a = abs(num) // p ** vp(abs(num), p) * (1 if num > 0 else -1)
        b = den // p ** vp(den, p)
        unit = a * pow(b, -1, 8 if p == 2 else 3) % (8 if p == 2 else 3)
        return unit == 1
    bad = [row for row in rows if not row[4] and any(not (is_sq_p(k, 2) and is_sq_p(k, 3)) for k in row[5])
           and row[6] and row[7]]
    print("non-degenerate curves with a locally non-square kappa that still pass:", len(bad))
    for b in bad:
        print("   ", b)


if __name__ == "__main__":
    main()
