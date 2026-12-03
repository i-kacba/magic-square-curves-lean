#!/usr/bin/env python3
"""Recompute every point-count certificate quoted in "The Picard Numbers of Magic Square Surfaces".

Run from the repository root (about one minute, single-threaded, exact integer arithmetic):

    .venv/bin/python papers/picard-numbers/certificates.py

What is computed, independently of the scripts elsewhere in the repository:

1. For the six-line types with Picard number 18 or 19, the character sums
   a_q = sum over P^2(F_q) of chi_q(product of the six cell forms), q = p, p^2, p^3, at the
   certificate primes; the characteristic polynomial of Frobenius on the anti-invariant part of H^2
   by Newton's identities and the functional equation; its cyclotomic part; the square class of
   F(1)F(-1) for the non-cyclotomic part F.
2. For the eight-line double planes: the substitution identities of the reflection quotients
   E_+, E_-, E_0; their singular fibres over Q and modulo the certificate primes (valuations of c_4,
   c_6 and the discriminant); the sums N_q = sum_s sum_x chi_q(cubic); the polynomials and square
   classes; the plane sums of the eight-line double planes and the identity a_q = N_q(E_+) + N_q(E_-)
   for the types 8a and 8b; the three split curves of 8c; the projective equivalences of the K3
   quotients E_+ of 8a and 8c with the six-line types 6g and 6l.

Output: papers/picard-numbers/certificates.json and LaTeX fragments in papers/picard-numbers/generated/.
The script compares its results with nine/picard/certificates.json and surfaces/picard/charpolys.json
and stops with an AssertionError on any disagreement.
"""
import json
import os
import sys
from fractions import Fraction
from itertools import combinations, permutations

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "generated")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)
import tables as TB  # noqa: E402  (names, cells, square classes)

x, s = sp.symbols("x s")


# ------------------------------------------------------------------ finite fields
class Fq:
    """F_q, q = p^r (r <= 3), elements coded as integers in base p; numpy tables for mul and chi."""

    def __init__(self, p, r):
        self.p, self.r, self.q = p, r, p ** r
        q = self.q
        self.modulus = self._irreducible()
        # multiplication by the generator candidate via pure Python, then log/exp tables
        for g in range(2, q) if q > 2 else [1]:
            powers = [1]
            cur = g
            while cur != 1:
                powers.append(cur)
                cur = self._mul(cur, g)
                if len(powers) > q:
                    raise RuntimeError
            if len(powers) == q - 1:
                break
        else:
            raise RuntimeError("no generator")
        self.exp = np.array(powers + powers, dtype=np.int64)
        self.log = np.full(q, -1, dtype=np.int64)
        self.log[np.array(powers)] = np.arange(q - 1)
        self.chi = np.zeros(q, dtype=np.int64)
        self.chi[1:] = np.where(self.log[1:] % 2 == 0, 1, -1)
        self.all = np.arange(q, dtype=np.int64)

    def _digits(self, a):
        return [(a // self.p ** k) % self.p for k in range(self.r)]

    def _irreducible(self):
        p, r = self.p, self.r
        if r == 1:
            return [0, 1]
        # monic of degree r <= 3 without roots is irreducible
        for code in range(p ** r):
            co = [(code // p ** k) % p for k in range(r)] + [1]
            if all(sum(c * pow(a, k, p) for k, c in enumerate(co)) % p for a in range(p)):
                return co
        raise RuntimeError

    def _mul(self, a, b):
        p, r = self.p, self.r
        da, db = self._digits(a), self._digits(b)
        prod = [0] * (2 * r - 1)
        for i, u in enumerate(da):
            for j, v in enumerate(db):
                prod[i + j] = (prod[i + j] + u * v) % p
        for k in range(2 * r - 2, r - 1, -1):
            c = prod[k]
            if c:
                for j in range(r + 1):
                    prod[k - r + j] = (prod[k - r + j] - c * self.modulus[j]) % p
        return sum(d * p ** k for k, d in enumerate(prod[:r]))

    # vectorised operations on arrays of codes
    def add(self, a, b):
        p = self.p
        out = np.zeros(np.broadcast(a, b).shape, dtype=np.int64)
        w = 1
        for _ in range(self.r):
            out += (((a // w) % p + (b // w) % p) % p) * w
            w *= p
        return out

    def smul(self, n, a):
        p = self.p
        n %= p
        out = np.zeros(np.shape(a), dtype=np.int64)
        w = 1
        for _ in range(self.r):
            out += ((n * ((a // w) % p)) % p) * w
            w *= p
        return out

    def mul(self, a, b):
        a, b = np.broadcast_arrays(a, b)
        zero = (a == 0) | (b == 0)
        out = self.exp[np.where(zero, 0, self.log[a] + self.log[b])]
        return np.where(zero, 0, out)

    def const(self, n):
        n = Fraction(n)
        return (n.numerator * pow(n.denominator, -1, self.p)) % self.p

    def poly(self, coeffs, a):
        """Evaluate a polynomial with rational coefficients (highest first) at the array a (Horner)."""
        out = np.full(np.shape(a), self.const(coeffs[0]), dtype=np.int64)
        for c in coeffs[1:]:
            out = self.add(self.mul(out, a), self.const(c))
        return out


_FIELDS = {}


def field(p, r):
    if (p, r) not in _FIELDS:
        _FIELDS[(p, r)] = Fq(p, r)
    return _FIELDS[(p, r)]


def plane_sum(cells, p, r):
    """sum over P^2(F_q) of chi(product of m + i S + j D over the cells)."""
    F = field(p, r)
    A = F.all
    Sg, Dg = A[:, None], A[None, :]
    total = 0
    # chart m = 1
    val = np.ones((F.q, F.q), dtype=np.int64)
    for i, j in cells:
        val = val * F.chi[F.add(F.add(1, F.smul(i, Sg)), F.smul(j, Dg))]
    total += int(val.sum())
    # chart (0 : 1 : D)
    val = np.ones(F.q, dtype=np.int64)
    for i, j in cells:
        val = val * F.chi[F.add(F.const(i), F.smul(j, A))]
    total += int(val.sum())
    # the point (0 : 0 : 1)
    v = 1
    for i, j in cells:
        v *= int(F.chi[F.const(j)])
    return total + v


# ------------------------------------------------------------------ Newton and the functional equation
def reconstruct(traces, p, d):
    """All monic integer polynomials of degree d with roots of absolute value p compatible with the traces
    and with the functional equation alpha -> p^2/alpha; returned as lists of coefficients, highest first."""
    T = sp.symbols("T")
    half = d // 2
    assert len(traces) >= half
    e = [Fraction(1)]
    for k in range(1, half + 1):
        e.append(sum((-1) ** (i - 1) * e[k - i] * traces[i - 1] for i in range(1, k + 1)) / k)
    out = []
    for eps in (1, -1):
        full = list(e) + [None] * (d - half)
        ok = True
        for k in range(0, half + 1):
            val = eps * Fraction(p) ** (d - 2 * k) * e[k]
            if full[d - k] is None:
                full[d - k] = val
            elif full[d - k] != val:
                ok = False
        if not ok or any(v.denominator != 1 for v in full):
            continue
        coeffs = [int((-1) ** k * full[k]) for k in range(d + 1)]
        # compare with all supplied traces
        ps = power_sums(coeffs, len(traces))
        if ps != list(traces):
            continue
        out.append(coeffs)
    return out


def power_sums(coeffs, n):
    d = len(coeffs) - 1
    e = [(-1) ** k * coeffs[k] for k in range(d + 1)]
    ps = []
    for k in range(1, n + 1):
        val = sum((-1) ** (i - 1) * (e[i] if i <= d else 0) * (ps[k - i - 1] if k - i >= 1 else 0)
                  for i in range(1, k)) + ((-1) ** (k - 1) * k * e[k] if k <= d else 0)
        ps.append(int(val))
    return ps


def analyse(coeffs, p):
    """Split a Frobenius polynomial into the part with roots p*(root of unity) and the rest F;
    return (factored string, number of such roots, degree of F, square class of F(1)F(-1) for the
    normalised F, flag: all roots of unity are +-1)."""
    T = sp.symbols("T")
    P = sp.Poly(coeffs, T, domain="QQ")
    d = P.degree()
    norm = sp.Poly(sp.expand(P.as_expr().subs(T, p * T) / p ** d), T, domain="QQ")   # monic, roots alpha/p
    cyc, rest, only_pm1 = 0, sp.Poly(1, T, domain="QQ"), True
    for fac, mult in norm.factor_list()[1]:
        fac = fac.monic()
        is_cyc = all(c.q == 1 for c in fac.all_coeffs()) and any(
            sp.rem(sp.cyclotomic_poly(n, T), fac.as_expr(), T) == 0 for n in range(1, 61) if sp.totient(n) == fac.degree())
        if is_cyc:
            cyc += fac.degree() * mult
            if fac.degree() != 1:
                only_pm1 = False
        else:
            # a root of unity would have an integral cyclotomic minimal polynomial
            assert any(c.q != 1 for c in fac.all_coeffs()), "irreducible integral non-cyclotomic factor"
            rest = rest * fac ** mult
    cls = None
    if rest.degree() > 0:
        val = rest.eval(1) * rest.eval(-1)
        cls = TB.squarefree(Fraction(int(val.p), int(val.q)))
    return sp.sstr(sp.factor(P.as_expr())), cyc, rest.degree(), cls, only_pm1


def latex_poly(coeffs, var="x"):
    T = sp.symbols(var)
    return sp.latex(sp.factor(sp.Poly(coeffs, T).as_expr()))


# ------------------------------------------------------------------ 1. six-line types
SIX_CERT = {"6b": (5, 7), "6e": (5,), "6f": (5, 7), "6g": (11,), "6h": (5, 11), "6i": (5, 11),
            "6j": (5, 7), "6l": (5, 11), "6m": (5, 7), "6n": (7,)}
STORED6 = json.load(open(os.path.join(ROOT, "surfaces", "picard", "charpolys.json")))
six = {}
for nm, primes in SIX_CERT.items():
    cells = TB.K3[nm]["cells"]
    d = TB.K3[nm]["d"]
    six[nm] = {}
    for p in primes:
        traces = [plane_sum(cells, p, r) for r in (1, 2, 3)]
        cands = reconstruct(traces, p, d)
        assert len(cands) == 1, (nm, p, traces, cands)
        fact, cyc, deg, cls, pm1 = analyse(cands[0], p)
        six[nm][p] = dict(traces=traces, coeffs=cands[0], factored=fact, tate_roots=cyc, noncyclotomic_degree=deg,
                          square_class=cls, tate_roots_pm1=pm1)
        stored = [c for c in STORED6[TB.BREMNER[nm]]["primes"][str(p)]]
        T = sp.symbols("x")
        assert any(sp.expand(sp.sympify(c["charpoly"].replace("^", "**")) - sp.Poly(cands[0], T).as_expr()) == 0
                   for c in stored), (nm, p)
        rho_p_bound = 16 + TB.K3[nm]["n3"] + cyc
        six[nm][p]["rho_bound"] = rho_p_bound
    rho = TB.K3[nm]["rho"]
    if rho == 18:
        assert min(v["rho_bound"] for v in six[nm].values()) == 18, nm
    else:
        assert all(v["rho_bound"] == 20 and v["tate_roots_pm1"] for v in six[nm].values()), nm
        classes = [v["square_class"] for v in six[nm].values()]
        assert len(set(classes)) == 2, (nm, classes)
EXPECT6 = {"6b": {5: 1, 7: 3}, "6f": {5: 6, 7: 10}, "6j": {5: 6, 7: 10}, "6m": {5: 6, 7: 10},
           "6h": {5: 6, 11: 2}, "6i": {5: 6, 11: 2}, "6l": {5: 6, 11: 2}}
for nm, e in EXPECT6.items():
    assert {p: six[nm][p]["square_class"] for p in e} == e, nm
assert six["6e"][5]["traces"][:2] == [0, -60] and six["6g"][11]["traces"][:2] == [-12, -252]
assert six["6n"][7]["traces"] == [3, -75, 531]

# the six types with Picard number 20: square class of |disc NS| from any prime with two non-cyclotomic roots
disc20 = {}
for nm in sorted(TB.K3):
    if TB.K3[nm]["rho"] != 20:
        continue
    found = {}
    for p in (5, 7, 11, 13, 17, 19):
        traces = [plane_sum(TB.K3[nm]["cells"], p, r) for r in ((1, 2, 3) if p <= 13 else (1, 2))]
        if len(traces) < TB.K3[nm]["d"] // 2:
            continue
        cands = reconstruct(traces, p, TB.K3[nm]["d"])
        if len(cands) != 1:
            continue
        fact, cyc, deg, cls, pm1 = analyse(cands[0], p)
        if deg == 2:
            found[p] = cls
    assert len(found) >= 2 and len(set(found.values())) == 1, (nm, found)
    disc20[nm] = dict(square_class=next(iter(found.values())), primes=sorted(found))
assert {k: v["square_class"] for k, v in disc20.items()} == {"6a": 2, "6c": 2, "6d": 1, "6k": 1, "6o": 6, "6p": 3}

# ------------------------------------------------------------------ 2. eight-line double planes
mm, SS, DD, zz, vv, ww = sp.symbols("m S D z v w")
REL = {"8a": (1, 0), "8b": (1, 1), "8c": (0, 0)}          # released cell of the representative used here
for nm, c in REL.items():
    assert TB.name([cc for cc in TB.CELLS if cc != c]) == nm


def octic(nm):
    return sp.Mul(*[mm + i * SS + j * DD for (i, j) in TB.CELLS if (i, j) != REL[nm]])


PARAM = {"8a": dict(a=1, H=1 - s, sub={mm: 1, SS: s, DD: zz}, scale=1),
         "8b": dict(a=2, H=1 - s, sub={mm: 1, SS: (s + zz) / 2, DD: (s - zz) / 2}, scale=sp.Rational(1, 16)),
         "8c": dict(a=1, H=1 - s**2, sub={mm: 1, SS: s, DD: zz}, scale=1)}
MODELS = {}
for nm, par in PARAM.items():
    A, C, H = (par["a"] + s) ** 2, (par["a"] - s) ** 2, par["H"]
    normal = H * (1 - zz**2) * (A - zz**2) * (C - zz**2)
    assert sp.expand(octic(nm).subs(par["sub"], simultaneous=True) - par["scale"] * normal) == 0
    F = H * (1 - vv) * (A - vv) * (C - vv)
    # E_+ : x = -H v, y = -H w, with w^2 = F
    plus = [-H, -H * A, -H * C]
    assert sp.expand(sp.Mul(*[(-H * vv) - e for e in plus]) - H**2 * F) == 0
    # E_- : u^2 = v F, x0 = AC/v, y0 = AC u / v^2, x = H x0, y = H y0
    minus = [H * A * C, H * A, H * C]
    lhs = sp.Mul(*[(H * A * C / vv) - e for e in minus])
    assert sp.simplify(lhs - H**2 * (A * C) ** 2 * vv * F / vv**4) == 0
    MODELS[nm + "+"] = dict(roots=plus, chi=2)
    MODELS[nm + "-"] = dict(roots=minus, chi=3)
# E_0 for 8c: u = S^2, v = D^2, w0 = S D w
uu = s                                                      # the base coordinate of E_0 is u = S^2, written s here
oct8c = sp.expand(octic("8c").subs({mm: 1}))
G0 = uu * (1 - uu) * vv * (1 - vv) * (vv**2 - 2 * (1 + uu) * vv + (1 - uu) ** 2)
assert sp.expand((SS * DD) ** 2 * oct8c - G0.subs({uu: SS**2, vv: DD**2}, simultaneous=True)) == 0
dd, RR = uu * (1 - uu), (1 - uu) ** 2
cubic0 = sp.expand((x - dd * RR) * (x**2 - 2 * dd * (1 + uu) * x + dd**2 * RR))
assert sp.simplify(cubic0.subs(x, dd * RR / vv) - (dd * RR) ** 2 * G0 / vv**4) == 0
MODELS["8c0"] = dict(cubic=cubic0, chi=2)
for key, mdl in MODELS.items():
    if "roots" in mdl:
        mdl["cubic"] = sp.expand(sp.Mul(*[x - e for e in mdl["roots"]]))
    P = sp.Poly(mdl["cubic"], x)
    mdl["a"] = [sp.Poly(c, s) for c in P.all_coeffs()[1:]]              # a2, a4, a6
    assert all(mdl["a"][i].degree() <= 2 * (i + 1) * mdl["chi"] for i in range(3)), key

KODAIRA_COMPONENTS = {"II": 1, "III": 2, "IV": 3, "IV*": 7, "III*": 8, "II*": 9}


def kodaira(v4, v6, vd):
    while v4 >= 4 and v6 >= 6 and vd >= 12:
        v4, v6, vd = v4 - 4, v6 - 6, vd - 12
    if vd == 0:
        return "I0", 1
    if v4 == 0:
        return "I%d" % vd, vd
    if v4 >= 2 and v6 >= 3 and vd >= 6 and (vd == 6 or (v4 == 2 and v6 == 3)):
        return "I%d*" % (vd - 6), vd - 6 + 5
    name = {2: "II", 3: "III", 4: "IV", 8: "IV*", 9: "III*", 10: "II*"}[vd]
    return name, KODAIRA_COMPONENTS[name]


def invariants_c(a2, a4, a6):
    c4 = 16 * a2**2 - 48 * a4
    c6 = -64 * a2**3 + 288 * a2 * a4 - 864 * a6
    disc = sp.Poly(sp.discriminant((x**3 + a2.as_expr() * x**2 + a4.as_expr() * x + a6.as_expr()), x), s) * 16
    return c4, c6, disc


def val_at(P, root, modulus=None):
    """Multiplicity of (s - root) in the polynomial P (over Q, or over F_p)."""
    if P.is_zero:
        return 10 ** 6
    if modulus:
        P = sp.Poly(P.as_expr(), s, modulus=modulus)
        lin = sp.Poly(s - (Fraction(root).numerator * pow(Fraction(root).denominator, -1, modulus)), s, modulus=modulus)
    else:
        lin = sp.Poly(s - sp.Rational(root), s)
    n = 0
    while True:
        qt, rm = sp.div(P, lin)
        if not rm.is_zero:
            return n
        P, n = qt, n + 1


def fibres(mdl, modulus=None):
    a2, a4, a6 = mdl["a"]
    c4, c6, disc = invariants_c(a2, a4, a6)
    chi = mdl["chi"]
    _, facs = sp.factor_list(disc.as_expr(), s)
    roots = []
    for fac, _mult in facs:
        fp = sp.Poly(fac, s)
        assert fp.degree() == 1, "bad fibre over an irrational point"
        roots.append(-fp.all_coeffs()[1] / fp.all_coeffs()[0])
    out = {}
    if modulus:
        red = [int(Fraction(int(r.p), 1) * pow(int(r.q), -1, modulus)) % modulus for r in roots]
        assert len(set(red)) == len(red), "bad places collide modulo p"
        degs = [sp.Poly(P.as_expr(), s, modulus=modulus).degree() if not sp.Poly(P.as_expr(), s, modulus=modulus).is_zero else -1
                for P in (c4, c6, disc)]
    else:
        degs = [P.degree() if not P.is_zero else -1 for P in (c4, c6, disc)]
    for r in roots:
        vs = [val_at(P, Fraction(int(r.p), int(r.q)), modulus) for P in (c4, c6, disc)]
        assert vs[0] < 4 or vs[1] < 6 or vs[2] < 12, "not minimal"
        out[str(r)] = kodaira(*vs)
    vs = [(4 * chi - degs[0]) if degs[0] >= 0 else 10 ** 6, (6 * chi - degs[1]) if degs[1] >= 0 else 10 ** 6,
          12 * chi - degs[2]]
    assert vs[0] < 4 or vs[1] < 6 or vs[2] < 12, "not minimal at infinity"
    if vs[2] > 0:
        out["oo"] = kodaira(*vs)
    return out


def euler_of(typ):
    if typ.endswith("*") and typ.startswith("I") and typ[1:-1].isdigit():
        return int(typ[1:-1]) + 6
    if typ.startswith("I") and typ[1:].isdigit():
        return int(typ[1:])
    return {"II": 2, "III": 3, "IV": 4, "IV*": 8, "III*": 9, "II*": 10}[typ]


EXPECT_FIB = {  # nine/picard/REPORT.md and reviews/nine-picard/REPORT.md
    "8a+": ({"0": "I0*", "1": "I0*", "2": "I2", "-2": "I2", "oo": "I2*"}, 18),
    "8a-": ({"0": "I0*", "2": "I2", "-2": "I2", "-1": "I4", "1": "I4*", "oo": "I6*"}, 29),
    "8b+": ({"0": "I2", "-1": "I2", "3": "I2", "-3": "I2", "1": "I2*", "oo": "I2*"}, 18),
    "8b-": ({"0": "I2", "-1": "I2", "3": "I2", "-3": "I2", "2": "I4", "-2": "I4", "1": "I2*", "oo": "I6*"}, 28),
    "8c+": ({"0": "I0*", "1": "I0*", "-1": "I0*", "2": "I2", "-2": "I2", "oo": "I2"}, 17),
    "8c0": ({"0": "III*", "1": "I4*", "4": "I2", "oo": "I3"}, 20)}
CERT_PRIMES = {"8a+": (11,), "8a-": (7, 11), "8b+": (19,), "8b-": (11,), "8c+": (7, 11), "8c0": ()}
for key, mdl in MODELS.items():
    if key == "8c-":
        continue
    fib = fibres(mdl)
    mdl["fibres"] = {k: v[0] for k, v in fib.items()}
    mdl["triv"] = 2 + sum(v[1] - 1 for v in fib.values())
    mdl["b2"] = 12 * mdl["chi"] - 2
    assert sum(euler_of(v[0]) for v in fib.values()) == 12 * mdl["chi"], key
    assert (mdl["fibres"], mdl["triv"]) == EXPECT_FIB[key], (key, mdl["fibres"], mdl["triv"])
    for p in CERT_PRIMES[key]:
        assert {k: v[0] for k, v in fibres(mdl, modulus=p).items()} == mdl["fibres"], (key, p)


def weierstrass_sum(mdl, p, r):
    """N_q = sum over s in P^1(F_q) and x in F_q of chi(x^3 + a2 x^2 + a4 x + a6)."""
    F = field(p, r)
    A = F.all
    co = [F.poly([Fraction(int(c.p), int(c.q)) for c in a.all_coeffs()], A) if not a.is_zero else np.zeros(F.q, dtype=np.int64)
          for a in mdl["a"]]
    X = A[:, None]
    val = F.add(F.mul(F.add(F.mul(F.add(X, co[0][None, :]), X), co[1][None, :]), X), co[2][None, :])
    total = int(F.chi[val].sum())
    # the fibre at infinity: leading coefficients in degree 2i*chi
    lead = []
    for i, a in enumerate(mdl["a"]):
        dg = 2 * (i + 1) * mdl["chi"]
        c = a.coeff_monomial(s**dg) if not a.is_zero else 0
        lead.append(F.const(Fraction(int(sp.Rational(c).p), int(sp.Rational(c).q))))
    val = F.add(F.mul(F.add(F.mul(F.add(A, lead[0]), A), lead[1]), A), lead[2])
    return total + int(F.chi[val].sum())


STORED8 = json.load(open(os.path.join(ROOT, "nine", "picard", "certificates.json")))
eight = {}
for key, primes in CERT_PRIMES.items():
    mdl = MODELS[key]
    d = mdl["b2"] - mdl["triv"]
    eight[key] = dict(chi=mdl["chi"], b2=mdl["b2"], trivial_rank=mdl["triv"], dimension=d, fibres=mdl["fibres"], primes={})
    for p in primes:
        rs = (1, 2) if p == 19 else (1, 2, 3)
        traces = [weierstrass_sum(mdl, p, r) for r in rs]
        assert traces[:len(STORED8[key][str(p)])] == STORED8[key][str(p)], (key, p, traces)
        cands = reconstruct(traces, p, d)
        assert len(cands) == 1, (key, p, traces, cands)
        fact, cyc, deg, cls, pm1 = analyse(cands[0], p)
        eight[key]["primes"][p] = dict(traces=traces, coeffs=cands[0], factored=fact, tate_roots=cyc,
                                       noncyclotomic_degree=deg, square_class=cls, tate_roots_pm1=pm1)
assert eight["8a+"]["primes"][11]["noncyclotomic_degree"] == 4
assert eight["8b+"]["primes"][19]["noncyclotomic_degree"] == 4
assert eight["8b-"]["primes"][11]["noncyclotomic_degree"] == 6
assert {p: (v["noncyclotomic_degree"], v["square_class"]) for p, v in eight["8a-"]["primes"].items()} == {7: (4, 30), 11: (4, 59)}
assert {p: (v["noncyclotomic_degree"], v["square_class"]) for p, v in eight["8c+"]["primes"].items()} == {7: (2, 6), 11: (2, 2)}
assert all(v["tate_roots_pm1"] for k in ("8a-", "8c+") for v in eight[k]["primes"].values())

# plane sums of the eight-line double planes; a_q = N_q(E_+) + N_q(E_-) for 8a and 8b
plane = {}
for nm in ("8a", "8b", "8c"):
    cells = [c for c in TB.CELLS if c != REL[nm]]
    plane[nm] = {}
    for p, rs in ((7, (1, 2, 3)), (11, (1, 2))):
        plane[nm][p] = [plane_sum(cells, p, r) for r in rs]
        if nm != "8c":
            for r, a in zip(rs, plane[nm][p]):
                assert a == weierstrass_sum(MODELS[nm + "+"], p, r) + weierstrass_sum(MODELS[nm + "-"], p, r), (nm, p, r)
assert plane["8a"][7] == [5, -103, 437]

# the three split curves on 8c
f8c = octic("8c")
assert sp.expand(f8c.subs(mm, 0) - (SS * DD * (SS + DD) * (SS - DD)) ** 2) == 0
r1 = sp.rem(sp.Poly(f8c, mm), sp.Poly(mm**2 - SS**2 - DD**2, mm)).as_expr()
assert sp.expand(r1 + 4 * SS**4 * DD**4) == 0
r2 = sp.rem(sp.Poly(f8c, mm), sp.Poly(mm**2 - SS**2 + 3 * DD**2, mm)).as_expr()
assert sp.expand(r2 - 12 * DD**4 * (SS**2 - 4 * DD**2) ** 2) == 0
# the invariant quotient of 8c by both reflections is a double plane branched along a quartic
assert sp.expand(oct8c - ((1 - uu) * (1 - vv) * ((1 - uu - vv) ** 2 - 4 * uu * vv)).subs({uu: SS**2, vv: DD**2}, simultaneous=True)) == 0


# projective equivalence of the K3 quotients E_+ (8a, 8c) with six-line types
def equivalent(src, dst):
    """Is there a projective map sending the six points src onto the six points dst (as sets)?  Return one."""
    src = [sp.Matrix(v) for v in src]
    frame = next(f for f in combinations(range(6), 4)
                 if all(sp.Matrix.hstack(*[src[i] for i in tr]).det() != 0 for tr in combinations(f, 3)))
    others = [i for i in range(6) if i not in frame]

    def frame_matrix(pts):
        M = sp.Matrix.hstack(*pts[:3])
        lam = M.solve(pts[3])
        return M * sp.diag(*lam)
    Ms = frame_matrix([src[i] for i in frame])
    for img in permutations(range(6), 4):
        pts = [sp.Matrix(dst[i]) for i in img]
        if any(sp.Matrix.hstack(*[pts[i] for i in tr]).det() == 0 for tr in combinations(range(4), 3)):
            continue
        g = frame_matrix(pts) * Ms.inv()
        rest = [sp.Matrix(dst[i]) for i in range(6) if i not in img]
        ims = [g * src[i] for i in others]
        if any(all(ims[a].cross(rest[b]).norm() == 0 for a, b in zip((0, 1), perm)) for perm in ((0, 1), (1, 0))):
            return g * (sp.ilcm(*[sp.Rational(e).q for e in g]) if True else 1)
    return None


# branch lines of E_+ after v = 1 + s*x (dual coordinates (1, s, x)): a + b s + c x = 0  <->  (a, b, c)
SRC = {"8a": [(0, 1, 0), (1, -1, 0), (0, 0, 1), (2, 1, -1), (-2, 1, -1), (1, 0, 0)],
       "8c": [(0, 1, 0), (1, -1, 0), (1, 1, 0), (0, 0, 1), (2, 1, -1), (-2, 1, -1)]}
X = sp.symbols("X")
for nm in ("8a", "8c"):
    H = PARAM[nm]["H"]
    lhs = sp.expand((H * (1 - vv) * ((1 + s) ** 2 - vv) * ((1 - s) ** 2 - vv)).subs(vv, 1 + s * X))
    assert sp.expand(lhs - s**2 * (-s * H * X * (s + 2 - X) * (s - 2 - X))) == 0
EQUIV = {}
# the matrices printed in the paper (Lemma 6.5); they act on the covectors of the branch lines
PAPER_M = {"8a": sp.Matrix([[1, 2, 2], [0, 0, 2], [1, 0, 0]]), "8c": sp.Matrix([[0, 1, -1], [0, 1, 1], [1, 0, 0]])}
for nm, target in (("8a", "6g"), ("8c", "6l")):
    hits = [t6 for t6 in sorted(TB.K3) if TB.K3[t6]["n3"] == len([1 for tr in combinations(SRC[nm], 3) if sp.Matrix(tr).det() == 0])
            and equivalent(SRC[nm], [TB.vec(c) for c in TB.K3[t6]["cells"]]) is not None]
    assert target in hits, (nm, hits)
    # the sign: each covector a of a branch line goes to lambda * (1, i, j) for a cell (i, j) of the target type;
    # the branch polynomial of E_+ is MINUS the product of the six forms, so it becomes -prod(lambda) * f_T:
    # E_+ is the quadratic twist of the six-line double plane by -prod(lambda)
    M = PAPER_M[nm]
    lam, image = 1, []
    for a in SRC[nm]:
        v = M * sp.Matrix(a)
        assert v[0] != 0
        lam *= v[0]
        image.append((int(v[1] / v[0]), int(v[2] / v[0])))
        assert sp.Matrix([1, image[-1][0], image[-1][1]]) * v[0] == v
    assert sorted(image) == sorted(TB.K3[target]["cells"]), (nm, image)
    twist = TB.squarefree(-lam)
    assert (int(lam), twist) == {"8a": (16, -1), "8c": (4, -1)}[nm]
    # the same sign in the traces: N_q(E_+) = chi_q(-1) * a_q(T), for the prime powers computed
    for p in (7, 11):
        for r in (1, 2, 3):
            sign = 1 if (p ** r) % 4 == 1 else -1
            assert weierstrass_sum(MODELS[nm + "+"], p, r) == sign * plane_sum(TB.K3[target]["cells"], p, r), (nm, p, r)
    EQUIV[nm] = dict(target=target, all_hits=hits, matrix=[[str(e) for e in row] for row in M.tolist()],
                     product_of_factors=int(lam), quadratic_twist=twist)


# ------------------------------------------------------------------ output
def write(fn, text):
    with open(os.path.join(OUT, fn), "w") as fh:
        fh.write("% generated by certificates.py; do not edit\n" + text)


rows = []
for nm in sorted(six):
    first = True
    for p, v in sorted(six[nm].items()):
        cl = "---" if TB.K3[nm]["rho"] == 18 else "$%d$" % v["square_class"]
        rows.append("%s & %d & %d & $%s$ & $%s$ & %d & %s \\\\" % (
            "\\ty{%s}" % nm if first else "", TB.K3[nm]["d"] if first else 0, p,
            ",\\ ".join(str(a) for a in v["traces"]), latex_poly(v["coeffs"]), v["rho_bound"], cl))
        if not first:
            rows[-1] = rows[-1].replace("& 0 &", "& &", 1)
        first = False
write("tab-k3cert.tex", "\n".join(rows) + "\n")

LABEL = {"8a+": "\\ty{8a}, $E_+$", "8a-": "\\ty{8a}, $E_-$", "8b+": "\\ty{8b}, $E_+$", "8b-": "\\ty{8b}, $E_-$",
         "8c+": "\\ty{8c}, $E_+$", "8c0": "\\ty{8c}, $E_0$"}


def fib_tex(fib):
    by = {}
    for place, typ in fib.items():
        by.setdefault(typ, []).append(place)
    out = []
    for typ, places in sorted(by.items(), key=lambda kv: (kv[0].endswith("*"), kv[0])):
        tt = "\\mathrm{" + typ[0] + ("II" if typ.startswith("III") else "") + "}"
        if typ.startswith("III"):
            tt = "\\mathrm{III}" + ("^*" if typ.endswith("*") else "")
        else:
            num = typ[1:].rstrip("*")
            tt = "\\mathrm{I}_{%s}" % num + ("^*" if typ.endswith("*") else "")
        pl = ", ".join("\\infty" if q == "oo" else q for q in sorted(places, key=lambda q: (q == "oo", abs(int(q)) if q != "oo" else 0, q)))
        out.append("%s\\,(%s)" % (tt, pl))
    return "$" + ";\\ ".join(out) + "$"


rows = []
for key in ("8a+", "8a-", "8b+", "8b-", "8c+", "8c0"):
    e = eight[key]
    rows.append("%s & %d & %d & %s & %d & %d \\\\" % (LABEL[key], e["chi"], e["b2"], fib_tex(e["fibres"]), e["trivial_rank"], e["dimension"]))
write("tab-fibres.tex", "\n".join(rows) + "\n")

rows = []
for key in ("8a+", "8a-", "8b+", "8b-", "8c+"):
    for p, v in sorted(eight[key]["primes"].items()):
        cl = "$%d$" % v["square_class"] if key in ("8a-", "8c+") else "---"
        rows.append("%s & %d & $%s$ & $%s$ & %d & %s \\\\" % (
            LABEL[key], p, ",\\ ".join(str(a) for a in v["traces"]), latex_poly(v["coeffs"]), v["noncyclotomic_degree"], cl))
write("tab-eightcert.tex", "\n".join(rows) + "\n")

json.dump(dict(six_line={k: {str(p): v for p, v in d.items()} for k, d in six.items()},
               eight_line={k: dict(v, primes={str(p): w for p, w in v["primes"].items()}) for k, v in eight.items()},
               plane_sums={k: {str(p): w for p, w in v.items()} for k, v in plane.items()},
               discriminant_classes_rho20=disc20,
               equivalences=EQUIV),
          open(os.path.join(HERE, "certificates.json"), "w"), indent=1, sort_keys=True)

if __name__ == "__main__":
    for nm in sorted(six):
        for p, v in sorted(six[nm].items()):
            print(nm, p, v["traces"], v["factored"], "rho_p <=", v["rho_bound"], "class", v["square_class"])
    for key in eight:
        print(key, eight[key]["fibres"], "Triv", eight[key]["trivial_rank"], "dim", eight[key]["dimension"])
        for p, v in sorted(eight[key]["primes"].items()):
            print("   ", p, v["traces"], v["factored"], "non-cyclotomic degree", v["noncyclotomic_degree"], "class", v["square_class"])
    print("plane sums", plane)
    print("square classes of |disc NS| for rho = 20:", disc20)
    print("equivalences", EQUIV)
    print("all certificates reproduced")
