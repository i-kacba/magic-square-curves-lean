#!/usr/bin/env python3
"""Status on X_A of the rational plane images found on the class-trivialising covers (PART3.md, §1).

For a rational plane curve with an explicit rational parametrisation (m, S, D)(t) over Q and a
configuration A: the geometric genus of the lift to X_A (rational base: 1 + 2^k(-1 + b/4), with k the
rank of the square classes of the kept-cell ratios and b the number of geometric branch places), and
for every complete line L of A whether its step class is constant on the lift (the vector of
delta_L * c_ref lies in the span of the kept-cell ratio vectors). Classes are F_2-vectors over the
Q-irreducible factors of the binary forms (geometric points counted by degree).
Run: nice -n 19 .venv/bin/python -B seven/marks/xa_status.py
"""
import sympy as sp

t = sp.symbols("t")
RELEASED = {"7a": [(-1, 0), (1, 0)], "7b": [(-1, -1), (-1, 0)], "7c": [(-1, 0), (0, -1)],
            "7d": [(-1, -1), (-1, 1)], "7e": [(-1, -1), (0, 1)], "7f": [(-1, -1), (1, 1)],
            "7g": [(-1, 0), (0, 0)], "7h": [(-1, -1), (0, 0)]}
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
LINES = {**{f"row{i}": ([(i, j) for j in (-1, 0, 1)], "D") for i in (-1, 0, 1)},
         **{f"col{j}": ([(i, j) for i in (-1, 0, 1)], "S") for j in (-1, 0, 1)},
         "diag+": ([(k, k) for k in (-1, 0, 1)], "S+D"), "diag-": ([(k, -k) for k in (-1, 0, 1)], "S-D")}


def odd_vec(f, deg):
    """Odd-multiplicity support of the binary form of degree deg given by f(t) (infinity included)."""
    f = sp.Poly(sp.expand(f), t)
    v = {}
    for g, e in sp.factor_list(f.as_expr(), t)[1]:
        if e % 2 and sp.Poly(g, t).degree() > 0:
            v[str(sp.Poly(g, t).monic().as_expr())] = sp.Poly(g, t).degree()
    if (deg - f.degree()) % 2:
        v["oo"] = 1
    return v


def span_rank(vecs):
    basis = []
    for v in vecs:
        v = set(v)
        for b in basis:
            if min(b) in v:
                v ^= b
        if v:
            for b in basis:
                if min(v) in b:
                    b ^= v
            basis.append(v)
    return basis


def in_span(v, basis):
    v = set(v)
    for b in basis:
        if min(b) in v:
            v ^= b
    return not v


def status(name, param, A):
    m, S, D = [sp.sympify(e) for e in param]
    deg = max(sp.Poly(sp.expand(e), t).degree() for e in (m, S, D))
    kept = [c for c in CELLS if c not in RELEASED[A]]
    cell = {c: sp.expand(m + c[0] * S + c[1] * D) for c in kept}
    if any(v == 0 for v in cell.values()):
        return f"{A} {name}: a kept cell vanishes (degenerate)"
    ref = kept[0]
    sizes = {}
    vecs = []
    for c in kept[1:]:
        v = odd_vec(cell[c] * cell[ref], 2 * deg)
        sizes.update(v)
        vecs.append(v)
    basis = span_rank(vecs)
    k = len(basis)
    support = set().union(*[set(v) for v in vecs]) if vecs else set()
    # a place is a branch place iff some ratio class is odd there
    b = sum(sizes[q] for q in support)
    genus = sp.Rational(4 - 4 * 2 ** k + 2 ** k * b, 4)
    step = {"D": D, "S": S, "S+D": S + D, "S-D": S - D}
    const = []
    for ln, (cs, st) in LINES.items():
        if all(c in kept for c in cs) and step[st] != 0:
            v = odd_vec(step[st] * cell[ref], 2 * deg)
            if in_span(v, basis):
                const.append(ln)
    return f"{A} {name}: lift genus {genus} (rank {k}, b = {b}); constant classes: {const or 'none'}"


# rational parametrisations of the plane images of PART3, section 1 (and PART2, section 1.4)
CURVES = [
    ("7a", "m^2+S^2-D^2", ("t^2+1", "2*t", "t^2+1+0*t") if False else ("t^2-1", "2*t", "t^2+1")),
    ("7b", "m^2+mS-SD+D^2", None),
    ("7c", "2m+S+D", ("t", "-2*t-1", "1")),
    ("7c", "3m+S+D", ("t", "-3*t-1", "1")),
    ("7c", "m+S+3D", ("t", "-t-3", "1")),
    ("7d", "2m+S", ("t", "-2*t", "1")),
    ("7e", "m+S-2D", ("t", "-t+2", "1")),
    ("7g", "m^2-S^2-D^2", ("t^2+1", "2*t", "t^2-1")),
    ("7h", "m^2-S^2-D^2", ("t^2+1", "2*t", "t^2-1")),
    ("7b", "2m+S (referee's omitted line)", ("t", "-2*t", "1")),
    ("7b", "2m+D (PART2 table, canonical orientation)", ("1", "t", "-2")),
    ("7b", "m+S-3D (PART2 table, canonical orientation)", ("t", "-t+3", "1")),
    ("7b", "2m-D (Bremner orientation, for comparison)", ("1", "t", "2")),
    ("7d", "2m-D", ("1", "t", "2")),
    ("7d", "2m+D", ("1", "t", "-2")),
    ("7d", "m+S-2D", ("t", "-t+2", "1")),
    ("7d", "m+S+2D", ("t", "-t-2", "1")),
    ("7g", "m+2S+D", ("t", "1", "-t-2")),
    ("7g", "m+2S-D", ("t", "1", "t+2")),
    ("7g", "m+3S+D", ("t", "1", "-t-3")),
    ("7g", "m+3S-D", ("t", "1", "t+3")),
]


def conic_param_7b():
    # m^2 + m S - S D + D^2 = 0 has the rational point (1 : -1 : 0); lines S = -m + u D through it
    m_, S_, D_, u = sp.symbols("m S D u")
    F = m_ ** 2 + m_ * S_ - S_ * D_ + D_ ** 2
    # substitute m = 1 + a s, S = -1 + b s, D = c s along direction (a, b, c) = (1, u, 1)? use pencil
    s = sp.symbols("s")
    G = sp.expand(F.subs({m_: 1, S_: -1 + t * s, D_: s}))
    sol = [r for r in sp.solve(G, s) if r != 0]
    r = sp.simplify(sol[0])
    num, den = sp.fraction(sp.together(r))
    return (sp.expand(den), sp.expand(-den + t * num), sp.expand(num))


def main():
    for A, name, param in CURVES:
        if param is None:
            param = conic_param_7b()
            m, S, D = param
            assert sp.expand(m ** 2 + m * S - S * D + D ** 2) == 0
        else:
            m, S, D = [sp.sympify(e) for e in param]
        print(status(name, (m, S, D), A))


if __name__ == "__main__":
    main()
