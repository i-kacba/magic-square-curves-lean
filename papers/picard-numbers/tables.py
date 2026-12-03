#!/usr/bin/env python3
"""Regenerate and verify every table of "The Picard Numbers of Magic Square Surfaces".

Run from the repository root:

    .venv/bin/python papers/picard-numbers/tables.py

Input: surfaces/invariants/configurations.json (names and cells of the 28 configurations).
Everything else is recomputed here from the definition of the nine cell forms
l_(i,j) = m + i*S + j*D, with exact integer and rational arithmetic (sympy).
The Picard numbers of the sixteen six-line double planes and the transcendental ranks of
the three eight-line double planes enter as the two dictionaries RHO6 and T8 below
(Theorems 5.1 and 6.1 of the paper); all sums are formed here.

Output: LaTeX fragments in papers/picard-numbers/generated/ (read by main.tex) and
papers/picard-numbers/tables.json.  The script stops with an AssertionError if any
number disagrees with the values stated in the refereed reports of the repository.
"""
import json
import os
from fractions import Fraction
from itertools import combinations
from math import comb

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "generated")
os.makedirs(OUT, exist_ok=True)

m, S, D, t, u = sp.symbols("m S D t u")
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def vec(c):
    return (1, c[0], c[1])


def form(c):
    return m + c[0] * S + c[1] * D


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det3(a, b, c):
    return dot(a, cross(b, c))


def squarefree(n):
    """Square class of a non-zero rational number, as a square-free integer."""
    n = Fraction(n)
    assert n != 0
    v = n.numerator * n.denominator
    sign = -1 if v < 0 else 1
    out = 1
    for p, e in sp.factorint(abs(v)).items():
        if e % 2:
            out *= p
    return sign * out


# ---------------------------------------------------------------- arrangement
TRIPLES = [frozenset(x) for x in combinations(CELLS, 3) if det3(*map(vec, x)) == 0]
assert len(TRIPLES) == 8
assert all(len(a & b) <= 1 for a, b in combinations(TRIPLES, 2))
PAIRS_ON_TRIPLE = {frozenset(p) for tr in TRIPLES for p in combinations(tr, 2)}
assert comb(9, 2) - len(PAIRS_ON_TRIPLE) == 12            # 12 double points
assert all(abs(det3(*map(vec, x))) <= 4 for x in combinations(CELLS, 3))
# no four concurrent lines: no four collinear grid points
assert not any(all(det3(*map(vec, y)) == 0 for y in combinations(x, 3)) for x in combinations(CELLS, 4))


def triples_in(A):
    A = frozenset(A)
    return [tr for tr in TRIPLES if tr <= A]


# ---------------------------------------------------------------- symmetries
def _d4():
    rot = lambda c: (-c[1], c[0])
    ref = lambda c: (c[0], -c[1])
    ident = tuple(CELLS)
    G, todo = {ident}, [ident]
    while todo:
        g = todo.pop()
        for h in (rot, ref):
            k = tuple(h(c) for c in g)
            if k not in G:
                G.add(k)
                todo.append(k)
    return [dict(zip(CELLS, g)) for g in sorted(G)]


D4 = _d4()
assert len(D4) == 8


def canon(A):
    A = [tuple(c) for c in A]
    return min(tuple(sorted(g[c] for c in A)) for g in D4)


CONF = json.load(open(os.path.join(ROOT, "surfaces", "invariants", "configurations.json")))
CONFIGS = {c["name"]: c for c in CONF["configurations"]}
NAME_OF = {canon(map(tuple, c["cells"])): c["name"] for c in CONF["configurations"]}
assert len(NAME_OF) == 28
for k, n in ((6, 16), (7, 8), (8, 3), (9, 1)):
    orbits = {canon(A) for A in combinations(CELLS, k)}
    assert len(orbits) == n and all(o in NAME_OF for o in orbits)


def name(A):
    return NAME_OF[canon(A)]


def cells(nm):
    return [tuple(c) for c in CONFIGS[nm]["cells"]]


def released(nm):
    A = set(cells(nm))
    return [c for c in CELLS if c not in A]


def mask(A):
    """Nine bits, rows j = 1, 0, -1 from the top, columns i = -1, 0, 1."""
    A = set(A)
    return "".join("1" if (i, j) in A else "0" for j in (1, 0, -1) for i in (-1, 0, 1))


# ---------------------------------------------------------------- invariants
def invariants(k):
    K2 = 2 ** (k - 3) * (k - 6) ** 2
    c2 = Fraction(2) ** (k - 4) * (k * k - 9 * k + 24)
    assert c2.denominator == 1
    c2 = int(c2)
    chi = Fraction(K2 + c2, 12)
    assert chi.denominator == 1
    pg = comb(k, 6) + 3 * comb(k, 8)
    assert pg == chi - 1
    b2 = c2 - 2
    return dict(K2=K2, c2=c2, chi=int(chi), pg=pg, b2=b2, h11=b2 - 2 * pg)


for k, (K2, c2, chi, pg, b2, h11) in {6: (0, 24, 2, 1, 22, 20), 7: (16, 80, 8, 7, 78, 64),
                                      8: (128, 256, 32, 31, 254, 192),
                                      9: (576, 768, 112, 111, 766, 544)}.items():
    assert invariants(k) == dict(K2=K2, c2=c2, chi=chi, pg=pg, b2=b2, h11=h11)


def euler_from_strata(A):
    """e of the resolution from the stratification of the blown-up plane."""
    k = len(A)
    t3 = len(triples_in(A))
    t2 = comb(k, 2) - 3 * t3
    e_open = 3 - 2 * k + t2 + 2 * t3
    e_smooth = 2 * (k + t3) - 2 * (t2 + 3 * t3)
    val = Fraction(2) ** (k - 1) * e_open + Fraction(2) ** (k - 2) * e_smooth + Fraction(2) ** (k - 3) * (t2 + 3 * t3)
    return int(val)


# ---------------------------------------------------------------- eigen-pieces
def even_subsets(A):
    A = sorted(A)
    for r in range(0, len(A) + 1, 2):
        for T in combinations(A, r):
            yield frozenset(T)


def piece(A, T):
    """(dimension of H^2_T, node part, intrinsic part) for an even subset T of A."""
    trs = triples_in(A)
    n0 = sum(1 for tr in trs if not (tr & T))
    n3 = sum(1 for tr in trs if tr <= T)
    if not T:
        return 1 + len(trs), len(trs), 1
    r = len(T)
    dim = 3 - 2 * r + comb(r, 2) + n0 - n3
    return dim, n0, dim - n0


def euler_DT(A, T):
    """Direct count e(P-hat) - e(D_T), as a check of the closed formula."""
    trs = triples_in(A)
    comps = len(T) + sum(1 for tr in trs if len(tr & T) % 2 == 1)
    nodes = 0
    for a, b in combinations(sorted(T), 2):
        if not any({a, b} <= tr for tr in trs):
            nodes += 1
    nodes += sum(len(tr & T) for tr in trs if len(tr & T) % 2 == 1)
    return 3 + len(trs) - (2 * comps - nodes)


# ---------------------------------------------------------------- the main inputs
# Theorem 5.1: Picard numbers of the minimal resolutions of the sixteen six-line double planes.
RHO6 = {"6a": 20, "6b": 19, "6c": 20, "6d": 20, "6e": 18, "6f": 19, "6g": 18, "6h": 19,
        "6i": 19, "6j": 19, "6k": 20, "6l": 19, "6m": 19, "6n": 18, "6o": 20, "6p": 20}
# Theorem 6.1: transcendental ranks of the three eight-line double planes.
T8 = {"8a": 9, "8b": 10, "8c": 8}
BREMNER = {"6a": "IV", "6b": "XI", "6c": "VI", "6d": "XIII", "6e": "XV", "6f": "X", "6g": "VIII",
           "6h": "VII", "6i": "XIV", "6j": "XII", "6k": "II", "6l": "XVI", "6m": "I", "6n": "IX",
           "6o": "V", "6p": "III"}
ROMAN = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8, "IX": 9, "X": 10,
         "XI": 11, "XII": 12, "XIII": 13, "XIV": 14, "XV": 15, "XVI": 16}
# Auel-Singer, arXiv:2609.09351v1, Table 2 (orbit: number of nodes, Picard rank), transcribed from the paper.
AS_TABLE2 = {1: (4, 19), 2: (8, 20), 13: (8, 20), 3: (0, 20), 4: (12, 20), 5: (4, 20), 6: (12, 20),
             7: (8, 19), 14: (8, 19), 8: (8, 18), 9: (4, 18), 10: (8, 19), 11: (12, 19), 12: (8, 19),
             15: (8, 18), 16: (4, 19)}
for nm, rho in RHO6.items():
    orbit = ROMAN[BREMNER[nm]]
    assert AS_TABLE2[orbit] == (4 * len(triples_in(cells(nm))), rho), nm


# ---------------------------------------------------------------- split curves on the six-line double planes
def f_of(T):
    return sp.Mul(*[form(c) for c in sorted(T)])


def restrict_line(T, P, Q):
    """f_T on the line through the integer points P, Q, as a polynomial in t, u."""
    pt = [t * P[i] + u * Q[i] for i in range(3)]
    return sp.expand(f_of(T).subs({m: pt[0], S: pt[1], D: pt[2]}, simultaneous=True))


def square_constant(poly, gens):
    """If poly = c * g^2 with c rational, return the square class of c; otherwise None."""
    poly = sp.Poly(poly, *gens)
    if poly.is_zero:
        return None
    c, factors = sp.factor_list(poly.as_expr(), *gens)
    if any(e % 2 for _, e in factors):
        return None
    return squarefree(Fraction(int(sp.numer(c)), int(sp.denom(c))))


def line_equation(P, Q):
    L = cross(P, Q)
    g = sp.igcd(*L)
    L = [x // g for x in L]
    if [x for x in L if x][0] < 0:
        L = [-x for x in L]
    return tuple(L)


def split_lines(T):
    """All lines meeting the six lines of T in three double points of T, with their constants."""
    T = sorted(T)
    trs = triples_in(T)
    out = {}
    first = T[0]
    for b in T[1:]:
        rest = [c for c in T if c not in (first, b)]
        c0 = rest[0]
        for d in rest[1:]:
            e, f = [c for c in rest if c not in (c0, d)]
            pairs = [(first, b), (c0, d), (e, f)]
            if any(any(set(p) <= tr for tr in trs) for p in pairs):
                continue                       # a pair meeting in a triple point of T
            pts = [cross(vec(x), vec(y)) for x, y in pairs]
            if det3(*pts) != 0:
                continue
            L = line_equation(pts[0], pts[1])
            c = square_constant(restrict_line(T, pts[0], pts[1]), (t, u))
            assert c is not None
            out[L] = c
    return out


def line_str(L):
    """The linear form with coefficient vector L in the order m, S, D, as LaTeX."""
    out = ""
    for a, x in zip(L, ("m", "S", "D")):
        if a == 0:
            continue
        sign = "-" if a < 0 else ("+" if out else "")
        out += sign + (str(abs(a)) if abs(a) != 1 else "") + x
    return out


# the conic used for the type 6p (the representative of configurations.json)
CONIC_6P = m**2 - 2*m*S - 2*S**2 + m*D + 2*S*D
CONIC_6P_PARAM = (t * (t + 2), t + 2, -(t**2 - 2*t - 2))
T6p = cells("6p")
assert sp.expand(CONIC_6P.subs(dict(zip((m, S, D), CONIC_6P_PARAM)), simultaneous=True)) == 0
_c = square_constant(sp.expand(f_of(T6p).subs(dict(zip((m, S, D), CONIC_6P_PARAM)), simultaneous=True)), (t,))
assert _c == 3
# the conic is smooth
assert sp.Matrix(3, 3, lambda i, j: sp.diff(CONIC_6P, (m, S, D)[i], (m, S, D)[j])).det() != 0

# choice of independent split classes for each type (lines given by coefficient vectors of (m, S, D))
SPLIT_CHOICE = {
    "6a": [(3, -1, -1)], "6b": [], "6c": [(0, 1, 0)], "6d": [(0, 1, 0), (2, -1, 0)], "6e": [],
    "6f": [(0, 1, 0)], "6g": [], "6h": [(0, 1, 0)], "6i": None, "6j": None, "6k": [(1, 0, 0), (0, 1, 0)],
    "6l": None, "6m": None, "6n": None, "6o": None, "6p": None,
}
K3 = {}
for nm in sorted(RHO6):
    T = cells(nm)
    n3 = len(triples_in(T))
    lines = split_lines(T)
    a = RHO6[nm] - 16 - n3
    # greedy choice of independent classes: distinct square classes are independent; two lines
    # with the same class are independent (|delta.delta'| <= 2 < 4); never three with one class.
    chosen, count = [], {}
    for L, c in sorted(lines.items(), key=lambda x: (abs(x[1]), x[1] < 0, [abs(v) for v in x[0]], x[0])):
        if count.get(c, 0) < 2 and len(chosen) < a:
            chosen.append((L, c))
            count[c] = count.get(c, 0) + 1
    conic = None
    if nm == "6p":
        # one conic is needed in addition: three lines with trivial class would not be covered by the criterion
        chosen = [(L, c) for L, c in chosen][:3]
        conic = 3
    chars = [c for _, c in chosen] + ([conic] if conic else [])
    assert len(chars) == a, (nm, lines, chosen)
    assert all(v <= 2 for v in {c: chars.count(c) for c in chars}.values())
    K3[nm] = dict(cells=T, n3=n3, n2=15 - 3 * n3, d=6 - n3, rho=RHO6[nm], a=a, t=22 - RHO6[nm],
                  all_split_lines=lines, chosen=chosen, conic=conic, chars=chars)

# the characters of the anti-invariant algebraic classes, as stated in the refereed reports
EXPECTED_CHARS = {"6a": [-2], "6b": [], "6c": [1], "6d": [1, -1], "6e": [], "6f": [1], "6g": [], "6h": [1],
                  "6i": [1], "6j": [-2], "6k": [-1, 1], "6l": [1, -3], "6m": [1, 3], "6n": [1],
                  "6o": [1, 1, 2], "6p": [-1, 1, 1, 3]}
for nm in K3:
    assert sorted(K3[nm]["chars"]) == sorted(EXPECTED_CHARS[nm]), (nm, K3[nm]["chars"])


# ---------------------------------------------------------------- Picard numbers
def six_types(A):
    return sorted(name(T) for T in combinations(sorted(A), 6))


def eight_types(A):
    return sorted(name(T) for T in combinations(sorted(A), 8))


def picard(A):
    k = len(A)
    b2 = invariants(k)["b2"]
    t6 = sum(22 - RHO6[x] for x in six_types(A))
    t8 = sum(T8[x] for x in eight_types(A)) if k >= 8 else 0
    return b2, t6, t8, b2 - t6 - t8


SURF = {}
for nm in ["7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h", "8a", "8b", "8c", "9a"]:
    A = cells(nm)
    k = len(A)
    inv = invariants(k)
    t3 = len(triples_in(A))
    assert euler_from_strata(A) == inv["c2"]
    dims = {}
    total = nodes_total = 0
    for T in even_subsets(A):
        dim, n0, intr = piece(A, T)
        if T:
            assert dim == euler_DT(A, T)
        blk = dims.setdefault(len(T), [0, 0])
        blk[0] += dim
        blk[1] += n0
        total += dim
        nodes_total += n0
    assert total == inv["b2"], (nm, total)
    assert nodes_total == 2 ** (k - 4) * t3
    b2, t6, t8, rho = picard(A)
    SURF[nm] = dict(k=k, cells=A, released=released(nm), t3=t3, t2=comb(k, 2) - 3 * t3,
                    nodes=2 ** (k - 4) * t3, blocks=dims, six=six_types(A), eight=eight_types(A),
                    t6=t6, t8=t8, rho=rho, **inv)
    assert CONFIGS[nm]["t3"] == t3 and CONFIGS[nm]["nodes"] == SURF[nm]["nodes"] and CONFIGS[nm]["t2"] == SURF[nm]["t2"]

assert [SURF[x]["rho"] for x in ("7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h")] == [60, 57, 61, 56, 56, 58, 54, 54]
assert [SURF[x]["t6"] for x in ("7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h")] == [18, 21, 17, 22, 22, 20, 24, 24]
assert [(SURF[x]["t6"], SURF[x]["rho"]) for x in ("8a", "8b", "8c")] == [(81, 164), (87, 157), (96, 150)]
assert (SURF["9a"]["t6"], SURF["9a"]["t8"], SURF["9a"]["rho"]) == (256, 84, 426)
assert SURF["9a"]["eight"] == ["8a"] * 4 + ["8b"] * 4 + ["8c"]
assert {r: sum(1 for x in SURF["9a"]["six"] if RHO6[x] == r) for r in (20, 19, 18)} == {20: 20, 19: 40, 18: 24}
assert {k: v[0] for k, v in SURF["9a"]["blocks"].items()} == {0: 9, 2: 120, 4: 198, 6: 352, 8: 87}
assert {k: v[1] for k, v in SURF["9a"]["blocks"].items()} == {0: 8, 2: 120, 4: 120, 6: 8, 8: 0}
for nm in ("7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h"):
    tt = SURF[nm]["t3"]
    assert {k: v[0] for k, v in SURF[nm]["blocks"].items()} == {0: 1 + tt, 2: 6 * tt, 4: 35 - 3 * tt, 6: 42 - 4 * tt}
# the eight-line pieces: dimension 15 - n3
for nm, dim in (("8a", 9), ("8b", 10), ("8c", 11)):
    A = cells(nm)
    assert piece(A, frozenset(A))[0] == dim == 15 - len(triples_in(A))
# transcendental rank 340 of the nine-square surface
assert SURF["9a"]["t6"] + SURF["9a"]["t8"] == 340 == 256 + 4 * 9 + 4 * 10 + 8
# where the 426 dimensions come from (Remark on the anatomy of NS of the nine-square surface)
_A9 = cells("9a")
_node = sum(piece(_A9, T)[1] for T in even_subsets(_A9) if T)
_four = sum(1 for T in combinations(_A9, 4) if not triples_in(T))
_six = sum(K3[name(T)]["a"] for T in combinations(_A9, 6))
assert (_node, _four, _six) == (248, 78, 88) and 9 + _node + _four + _six + 3 == 426
# multiplicities of the types among the subsets of the nine cells (also proved in MagicSquareCurves/Picard.lean)
assert [SURF["9a"]["six"].count(x) for x in sorted(RHO6)] == [4, 8, 4, 4, 8, 8, 8, 8, 4, 4, 2, 4, 4, 8, 4, 2]
# defects h^{1,1} - rho
assert [SURF[x]["h11"] - SURF[x]["rho"] for x in SURF] == [4, 7, 3, 8, 8, 6, 10, 10, 28, 35, 42, 118]
# bounds of Proposition 9.1
assert 766 - (68 * 2 + 16 * 4) - 9 * 6 == 512
assert all(SURF["9a"]["six"].count(x) == 8 for x in ("6e", "6g", "6n"))
# the bounds that use fewer inputs
assert 766 - (84 * 2 + 24 * 2) - 9 * 6 == 496 and 766 - 256 - 9 * 6 == 456 and 766 - 256 - (4 * 9 + 4 * 10 + 11) == 423


# ---------------------------------------------------------------- Galois characters (seven cells)
def tp_point(tr):
    a, b, _ = sorted(tr)
    return cross(vec(a), vec(b))


def node_characters(A):
    out = []
    for tr in triples_in(A):
        P = tp_point(tr)
        rest = sorted(set(A) - tr)
        for T in even_subsets(rest):
            if T:
                val = 1
                for c in T:
                    val *= dot(vec(c), P)
                out.append(squarefree(val))
    return out


def dp_character(T):
    """Square class of the anti-invariant class of the double plane on four lines without triple point."""
    T = sorted(T)
    vals = set()
    a = T[0]
    for b in T[1:]:
        c, d = [x for x in T if x not in (a, b)]
        P, Q = cross(vec(a), vec(b)), cross(vec(c), vec(d))
        val = dot(vec(c), P) * dot(vec(d), P) * dot(vec(a), Q) * dot(vec(b), Q)
        vals.add(squarefree(val))
        assert square_constant(sp.expand(sp.Mul(*[form(x) for x in T]).subs(
            {m: t * P[0] + u * Q[0], S: t * P[1] + u * Q[1], D: t * P[2] + u * Q[2]}, simultaneous=True)), (t, u)) == squarefree(val)
    assert len(vals) == 1
    return vals.pop()


DP_ALL = {}
for T in combinations(CELLS, 4):
    if not triples_in(T):
        DP_ALL[frozenset(T)] = dp_character(T)
assert len(DP_ALL) == 78
_dist = {}
for c in DP_ALL.values():
    _dist[c] = _dist.get(c, 0) + 1
assert _dist == {1: 50, 3: 12, 6: 8, -2: 4, -3: 4}, _dist

CLASSES = [-6, -3, -2, -1, 1, 2, 3, 6]
GALOIS = {}
for nm in ("7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h"):
    A = cells(nm)
    chars = [1] * (1 + SURF[nm]["t3"])
    parts = dict(trivial=1 + SURF[nm]["t3"])
    nc = node_characters(A)
    chars += nc
    dc = [DP_ALL[frozenset(T)] for T in combinations(sorted(A), 4) if not triples_in(T)]
    chars += dc
    kc = [c for T in combinations(sorted(A), 6) for c in K3[name(T)]["chars"]]
    chars += kc
    parts.update(node=len(nc), dp=len(dc), k3=len(kc))
    assert len(chars) == SURF[nm]["rho"], (nm, len(chars))
    mult = {c: chars.count(c) for c in CLASSES}
    assert sum(mult.values()) == len(chars)
    gens = {c for c in chars if c != 1}
    span = {1}
    for g in gens:
        span |= {squarefree(x * g) for x in span}
    GALOIS[nm] = dict(mult=mult, parts=parts, group=sorted(span))
EXPECTED_MULT = {  # reviews/ns-field/REPORT.md
    "7a": [0, 0, 6, 9, 33, 12, 0, 0], "7b": [0, 1, 4, 7, 32, 10, 2, 1], "7c": [0, 1, 8, 4, 32, 13, 1, 2],
    "7d": [0, 3, 1, 9, 32, 4, 5, 2], "7e": [0, 2, 4, 6, 30, 7, 4, 3], "7f": [0, 2, 0, 13, 36, 0, 7, 0],
    "7g": [0, 0, 2, 1, 31, 12, 4, 4], "7h": [0, 2, 0, 1, 30, 8, 9, 4]}
for nm, row in EXPECTED_MULT.items():
    assert [GALOIS[nm]["mult"][c] for c in CLASSES] == row, (nm, GALOIS[nm]["mult"])
assert GALOIS["7a"]["group"] == [-2, -1, 1, 2] and GALOIS["7f"]["group"] == [-3, -1, 1, 3]
for nm in ("7b", "7c", "7d", "7e", "7g", "7h"):
    assert GALOIS[nm]["group"] == CLASSES


# eight and nine cells: the same enumeration, with the eight-line pieces of Theorem 6.1
# (no anti-invariant algebraic class for 8a and 8b; the classes 1, -1, 3 for 8c)
CHARS8 = {"8a": [], "8b": [], "8c": [1, -1, 3]}
GALOIS89 = {}
for nm in ("8a", "8b", "8c", "9a"):
    A = cells(nm)
    chars = [1] * (1 + SURF[nm]["t3"]) + node_characters(A)
    chars += [DP_ALL[frozenset(T)] for T in combinations(sorted(A), 4) if not triples_in(T)]
    chars += [c for T in combinations(sorted(A), 6) for c in K3[name(T)]["chars"]]
    chars += [c for T in combinations(sorted(A), 8) for c in CHARS8[name(T)]]
    assert len(chars) == SURF[nm]["rho"], (nm, len(chars))
    span = {1}
    for g in {c for c in chars if c != 1}:
        span |= {squarefree(x * g) for x in span}
    assert sorted(span) == CLASSES
    GALOIS89[nm] = {c: chars.count(c) for c in CLASSES}
EXPECTED_MULT89 = {  # exotic/second/data/ns_field_89.json and two further independent enumerations
    "8a": [0, 2, 15, 18, 86, 34, 5, 4], "8b": [0, 5, 7, 23, 86, 21, 11, 4],
    "8c": [0, 4, 4, 5, 82, 32, 15, 8], "9a": [0, 8, 28, 57, 222, 84, 19, 8]}
for nm, row in EXPECTED_MULT89.items():
    assert [GALOIS89[nm][c] for c in CLASSES] == row, (nm, GALOIS89[nm])

# ---------------------------------------------------------------- LaTeX output
def write(fn, text):
    with open(os.path.join(OUT, fn), "w") as fh:
        fh.write("% generated by tables.py; do not edit\n" + text)


def cellstr(cs):
    return "\\ ".join("(%d,%d)" % c for c in cs).replace("-", "{-}")


def exps(types):
    out = []
    for x in sorted(set(types)):
        n = types.count(x)
        out.append("\\ty{%s}" % x + ("^{%d}" % n if n > 1 else ""))
    return " ".join("$%s$" % x for x in out)


def cls(c):
    return "$%d$" % c


# Table: the twelve configurations with at least seven cells
rows = []
for nm in ["7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h", "8a", "8b", "8c", "9a"]:
    s = SURF[nm]
    rel = "$" + cellstr(s["released"]) + "$" if s["released"] else "---"
    rows.append("\\ty{%s} & \\gm{%s} & %s & %d & %d & %d & %d & %d & %d \\\\" % (
        nm, mask(s["cells"]), rel, s["t3"], s["t2"], s["nodes"], s["t6"], s["t8"], s["rho"]))
    if nm in ("7h", "8c"):
        rows.append("\\midrule")
write("tab-configs.tex", "\n".join(rows) + "\n")

# Table: invariants by k
rows = []
for k in (6, 7, 8, 9):
    v = invariants(k)
    rows.append("%d & %d & %d & %d & %d & %d & %d & %d & %d \\\\" % (
        k, k - 3, v["K2"], v["c2"], v["chi"], v["pg"], v["b2"], v["h11"], 2 ** (k - 4)))
write("tab-invariants.tex", "\n".join(rows) + "\n")

# Table: decomposition into pieces
rows = []
for nm in ["7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h", "8a", "8b", "8c", "9a"]:
    s = SURF[nm]
    eight = exps(s["eight"]) if s["eight"] else "---"
    rows.append("\\ty{%s} & %s & %d & %s & %d & %d \\\\" % (nm, exps(s["six"]), s["t6"], eight, s["t8"], s["rho"]))
    if nm in ("7h", "8c"):
        rows.append("\\midrule")
write("tab-decomp.tex", "\n".join(rows) + "\n")

# Table: dimensions of the blocks
rows = []
for nm in ["7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h", "8a", "8b", "8c", "9a"]:
    s = SURF[nm]
    cols = []
    for r in (0, 2, 4, 6, 8):
        if r in s["blocks"]:
            dim, nod = s["blocks"][r]
            cols.append("%d\\,(%d)" % (dim, nod))
        else:
            cols.append("---")
    rows.append("\\ty{%s} & %s & %d & %d \\\\" % (nm, " & ".join(cols), s["b2"], s["nodes"]))
    if nm in ("7h", "8c"):
        rows.append("\\midrule")
write("tab-blocks.tex", "\n".join(rows) + "\n")

# Table: the sixteen six-line types
rows = []
for nm in sorted(K3):
    e = K3[nm]
    curves = ["$%s$\\,$[%d]$" % (line_str(L), c) for L, c in e["chosen"]]
    if e["conic"]:
        curves.append("$Q$\\,$[%d]$" % e["conic"])
    rows.append("\\ty{%s} & \\gm{%s} & $%s$ & %s & %d & %d & %d & %d & %s \\\\" % (
        nm, mask(e["cells"]), cellstr([c for c in CELLS if c not in e["cells"]]), BREMNER[nm], e["n3"],
        e["rho"], e["a"], e["t"], ", ".join(curves) if curves else "---"))
write("tab-k3.tex", "\n".join(rows) + "\n")

# Table: Galois multiplicities
rows = []
for nm in ("7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h"):
    g = GALOIS[nm]
    field = {4: None}.get(len(g["group"]))
    if g["group"] == [-2, -1, 1, 2]:
        fld = "$\\Q(\\zeta_8)$"
    elif g["group"] == [-3, -1, 1, 3]:
        fld = "$\\Q(\\zeta_{12})$"
    else:
        fld = "$\\Q(\\zeta_{24})$"
    rows.append("\\ty{%s} & %s & %d & %s \\\\" % (nm, " & ".join(str(g["mult"][c]) for c in CLASSES),
                                                 SURF[nm]["rho"], fld))
write("tab-galois.tex", "\n".join(rows) + "\n")

rows = []
for nm in ("8a", "8b", "8c", "9a"):
    rows.append("\\ty{%s} & %s & %d \\\\" % (nm, " & ".join(str(GALOIS89[nm][c]) for c in CLASSES), SURF[nm]["rho"]))
write("tab-galois89.tex", "\n".join(rows) + "\n")

# Table: where the characters come from
rows = []
for nm in ("7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h"):
    p = GALOIS[nm]["parts"]
    rows.append("\\ty{%s} & %d & %d & %d & %d & %d \\\\" % (nm, p["trivial"], p["node"], p["dp"], p["k3"], SURF[nm]["rho"]))
write("tab-galois-parts.tex", "\n".join(rows) + "\n")

json.dump(
    dict(surfaces={k: {kk: vv for kk, vv in v.items() if kk not in ("cells", "released")} | dict(
        cells=[list(c) for c in v["cells"]], released=[list(c) for c in v["released"]]) for k, v in SURF.items()},
        six_line={k: dict(n3=v["n3"], rho=v["rho"], extra=v["a"], transcendental=v["t"], characters=v["chars"],
                          split_lines={line_str(L): c for L, c in v["all_split_lines"].items()},
                          chosen=[line_str(L) for L, _ in v["chosen"]] + (["conic"] if v["conic"] else []))
                  for k, v in K3.items()},
        galois={k: dict(multiplicities={str(c): n for c, n in v["mult"].items()}, parts=v["parts"],
                        square_classes=v["group"]) for k, v in GALOIS.items()},
        galois_eight_nine={k: {str(c): n for c, n in v.items()} for k, v in GALOIS89.items()}),
    open(os.path.join(HERE, "tables.json"), "w"), indent=1, sort_keys=True)

if __name__ == "__main__":
    for nm in sorted(K3):
        e = K3[nm]
        print(nm, "n3=%d rho=%d extra=%d" % (e["n3"], e["rho"], e["a"]),
              "split lines:", {line_str(L): c for L, c in e["all_split_lines"].items()},
              "chosen:", [line_str(L) for L, _ in e["chosen"]], "conic" if e["conic"] else "")
    for nm, s in SURF.items():
        print(nm, "t3=%d nodes=%d b2=%d t6=%d t8=%d rho=%d" % (s["t3"], s["nodes"], s["b2"], s["t6"], s["t8"], s["rho"]))
    for nm, g in GALOIS.items():
        print(nm, g["mult"], g["parts"], g["group"])
    for nm, g in GALOIS89.items():
        print(nm, g)
    print("all checks passed; tables written to", os.path.relpath(OUT, ROOT))
