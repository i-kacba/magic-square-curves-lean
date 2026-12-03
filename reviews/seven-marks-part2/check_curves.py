"""Verify the plane equations, branch ranks and the constant-mark line cases."""

import json
from itertools import product
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
t, m, s, d, x, z, w = sp.symbols("t m S D x z w")


def branch_stats(cells, field=sp.QQ):
    """Relative square-class rank and geometric branch number on P^1_t."""
    supports = []
    for cell in cells:
        num, den = sp.cancel(cell, t, domain=field).as_numer_denom()
        num, den = [sp.Poly(p, t, domain=field) for p in (num, den)]
        support = {f.monic().as_expr()
                   for p in (num, den) for f, e in p.factor_list()[1] if e % 2}
        if (num.degree()-den.degree()) % 2:
            support.add(sp.oo)
        supports.append(support)
    span = {frozenset()}
    odd = set()
    for support in supports[1:]:
        v = support ^ supports[0]
        odd.update(v)
        span |= {a ^ v for a in span}
    rank = len(span).bit_length() - 1
    places = sum(1 if f == sp.oo else sp.degree(f, t) for f in odd)
    return rank, places


def rational_curves():
    rows = [-1, 0, 1]
    original_quintic = m*(m+s)**4-2*d**2*(m**3+4*m**2*s+5*m*s*s+2*s**3)+d**4*(5*m+4*s)
    affine = sp.expand(original_quintic.subs({m: x, s: t-x, d: 1}, simultaneous=True))
    assert sp.expand(affine - (x*(t*t+1)**2 - 4*t*(t*t-1))) == 0
    u = 4*t*(t*t-1)/(t*t+1)**2
    assert sp.cancel(u+1 - (t*t+2*t-1)**2/(t*t+1)**2) == 0
    assert sp.cancel(u-1 + (t*t-2*t-1)**2/(t*t+1)**2) == 0
    assert sp.cancel(2*u-t + t*(t*t-3)**2/(t*t+1)**2) == 0
    assert branch_stats([u+j for j in rows] + [t+j for j in rows] + [2*u-t]) == (3, 4)
    print("7d quintic: rank 3, 4 branch places, 8 genus-one components, obstruction -1")

    assert branch_stats([t+j for j in rows]+[-t+j for j in rows]+[3*t-1]) == (3, 4)
    print("Omitted 7b line X+X'=0: rank 3, 4 branch places")
    assert branch_stats([t+j for j in rows]+[-t+j for j in rows]+[3*t]) == (2, 3)
    print("7d line X+X'=0: rank 2, 3 branch places")
    field = sp.QQ.algebraic_field(sp.I)
    u = sp.I*(t*t-1)/(2*t)
    for eps in (1, -1):
        x0 = eps*u
        assert branch_stats([x0+j for j in rows]+[t+j for j in rows]+[2*x0-t-1],
                            field) == (3, 4)
    print("Omitted conjugate 7b conics: rank 3, 4 branch places each")

    u = t
    v = -(t*t+1)**2/(4*t*(t*t-1))
    f = 5*m**4+4*m**3*s-2*m*m*d*d-4*m*s*d*d+d**4
    assert sp.cancel(f.subs({m:u, s:v-u, d:1}, simultaneous=True)) == 0
    assert branch_stats([u+j for j in rows]+[v+j for j in rows]+[2*u-v]) == (2, 3)
    print("7d quartic: rank 2, 3 branch places, 16 rational components")


def elliptic_quartic():
    marks = (m*m-d*d)**2 - 8*m**3*s + 8*m*d*d*s + 2*m*m*s*s + 14*d*d*s*s + 8*m*s**3 + s**4
    lowdegree = (m*m+4*m*s-3*s*s-d*d)**2-8*s*s*((m-s)**2-d*d)
    assert sp.expand(marks-lowdegree.subs(s,-s)) == 0
    f = sp.expand(lowdegree.subs({m:(x+z)/2, d:(x-z)/2, s:1}, simultaneous=True))
    quotient = (x+2)**2*z*z+2*(x-2)*(2*x+1)*z+(2*x-1)**2
    assert sp.expand(f-quotient) == 0
    assert sp.expand(sp.discriminant(f, z)+96*(x**3-x)) == 0
    z1 = (12*w-(x-2)*(2*x+1))/(x+2)**2
    product = (x**3-x)*(x+z1-2)/2
    difference = sp.cancel(product-2*(3*w*(w-1)/(x+2))**2).as_numer_denom()[0]
    assert sp.rem(difference, 6*w*w+x**3-x, w) == 0
    print("7g quartic equals reflected Phi and quotients Proposition 16. Class-2 identity checked.")


def line_j():
    data = ROOT / "surfaces/invariants"
    lines = json.loads((data / "lines.json").read_text())["per_configuration"]
    configs = json.loads((data / "configurations.json").read_text())["configurations"]
    results = set()
    for conf in configs:
        name = conf["name"]
        if conf["k"] != 7:
            continue
        for line in lines[name]:
            if line["genus"] != 1 or line["degenerate_all_nine"]:
                continue
            coefficients = sp.Matrix(line["line"])
            if not any(coefficients.dot(sp.Matrix(node["point"])) == 0
                       for node in conf["triple_points"]):
                continue
            crossings = set()
            for i, j in conf["cells"]:
                point = coefficients.cross(sp.Matrix([1, i, j]))
                scale = next(c for c in point if c != 0)
                crossings.add(tuple(point/scale))
            assert len(crossings) == 4
            P, Q, R, S = [sp.Matrix(c) for c in sorted(crossings)]
            component = next(k for k, c in enumerate(P.cross(Q)) if c)
            det = lambda A, B: A.cross(B)[component]
            lam = det(P,R)*det(Q,S)/(det(P,S)*det(Q,R))
            j = 256*(1-lam+lam*lam)**3/(lam*lam*(1-lam)**2)
            if name == "7a" and list(coefficients) == [3, -1, -1]:
                assert j == sp.Rational(21952, 9)
            results.add(j)
            print(name, line["equation"], "j =", j)
    print("j on non-degenerate constant-mark lines:", sorted(results))


if __name__ == "__main__":
    rational_curves()
    elliptic_quartic()
    line_j()
