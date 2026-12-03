"""Classes of curves in NS(S~_A^L) for the Campedelli quotients (PART2.md, section 2).

Rational basis of NS(S~) (x) Q (REPORT.md, Proposition 6.1, corrected in PART2 section 2):
  K (K^2 = 2) and seven mutually orthogonal roots rho_T (rho_T^2 = -2), one for each non-zero character
  T in W_L (the complements of the Fano lines):
    rho_T = E_i      if T contains the collinear triple of the node i,
    rho_T = r_T      = Delta_T / 2 otherwise, Delta_T = M_T^+ - M_T^- for a fixed diagonal M_T of the
                       quadrilateral of the four lines of T.
A class x is recorded by its "coordinates" (d; n_T) = (K.x; rho_T.x), so that
  x = (d/2) K - (1/2) sum_T n_T rho_T,   x^2 = (d^2 - |n|^2)/2,   p_a = (d^2 + 2d + 4 - |n|^2)/4.

For an irreducible plane curve Gamma (birational parametrisation F(t, u) of degree e) and a component C
of its preimage on S~ (not inside a branch line):
  m   = deg(C -> Gamma) = 8 / #(N(Gamma) cap W_L),
  K.C = m e / 2,   E_i.C = m mu_i / 2 (mu_i = multiplicity of Gamma at the triple point i),
  r_T.C = 0 unless T in N(Gamma), and then r_T.C = (m/2) sum_j eps_j mult_j over the points of
  Gamma~ over Gamma cap M_T (vertices excluded, see `class_of`), eps_j = +-1 comparing the branch of
  sqrt(prod_T l_c) along C with the half M_T^+ (proof in PART2.md, Lemma 2.2).
Numerical evaluation (mpmath, 60 digits) only decides signs that are exactly +-1; every eps is checked to be
within 1e-30 of +-1.
"""
import itertools
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from campedelli import (CELLS, mask, cells_of, popcount, W_of, COLLINEAR_TRIPLES, form,  # noqa: E402
                        admissible_structures, load_configurations)

mp.mp.dps = 60
t, u = sp.symbols("t u")


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def prim(v):
    g = 0
    for x in v:
        g = sp.igcd(g, int(x))
    v = tuple(int(x) // g for x in v)
    for x in v:
        if x != 0:
            if x < 0:
                v = tuple(-y for y in v)
            break
    return v


def lval(c, P):
    return P[0] + c[0] * P[1] + c[1] * P[2]


class Setup:
    """Lattice data of S_A^L."""

    def __init__(self, A, lines):
        self.A = [tuple(c) for c in A]
        self.lines = lines
        self.W = sorted(W_of(self.A, lines) - {0})
        self.nodes = []  # (mask of collinear triple, point)
        for tri in COLLINEAR_TRIPLES:
            if all(c in self.A for c in tri):
                P = prim(cross(form(tri[0]), form(tri[1])))
                self.nodes.append((mask(tri), P))
        self.root = {}   # T -> ('E', node index) or ('r', diagonal data)
        for T in self.W:
            inside = [k for k, (tm, P) in enumerate(self.nodes) if tm & T == tm]
            assert len(inside) <= 1
            if inside:
                self.root[T] = ("E", inside[0])
            else:
                self.root[T] = ("r", self._diagonal(T))
        self.order = list(self.W)

    def _diagonal(self, T):
        a, b, c, e = cells_of(T)
        options = []
        for (p, q), (r, s) in (((a, b), (c, e)), ((a, c), (b, e)), ((a, e), (b, c))):
            v1 = prim(cross(form(p), form(q)))
            v2 = prim(cross(form(r), form(s)))
            M = prim(cross(v1, v2))  # coefficients of the line through v1, v2
            is_cell = any(prim(form(x)) == M for x in CELLS)
            cT = lval(p, v2) * lval(q, v2) * lval(r, v1) * lval(s, v1)
            options.append({"pairs": ((p, q), (r, s)), "v1": v1, "v2": v2, "M": M, "cT": cT, "cell": is_cell})
        good = [o for o in options if not o["cell"]]
        o = (good or options)[0]
        o["alternatives"] = options
        return o

    def node_of_T(self, T):
        r = self.root[T]
        return r[1] if r[0] == "E" else None

    def basis_names(self):
        out = []
        for T in self.order:
            r = self.root[T]
            out.append(f"E{r[1]}" if r[0] == "E" else "r" + "".join(f"{x}" for x in []) + fmtT(T))
        return out


def fmtT(T):
    return "{" + ",".join(f"({a},{b})" for a, b in cells_of(T)) + "}"


# --- curve data -----------------------------------------------------------------------------------
def compose(c, F):
    return sp.expand(F[0] + c[0] * F[1] + c[1] * F[2])


def relation_data(cells, F):
    """N (set of masks of even subsets of `cells` with prod constant x square on the curve) and the
    factorisation data needed for square roots."""
    fac = {}
    for c in cells:
        cst, fl = sp.factor_list(compose(c, F), t, u)
        d = {}
        for g, e in fl:
            P = sp.Poly(g, t, u)
            cont, pr = P.primitive()
            sg = 1
            if pr.LC() < 0:
                pr = -pr
                sg = -1
            cst = sp.Rational(cst) * (sp.Rational(cont) * sg) ** e
            d[pr.as_expr()] = d.get(pr.as_expr(), 0) + e
        fac[c] = (sp.Rational(cst), d)
    keys = sorted({k for c in cells for k in fac[c][1]}, key=str)
    par = {c: tuple(fac[c][1].get(k, 0) % 2 for k in keys) for c in cells}
    full = mask(cells)
    N = {}
    for T in range(1 << 9):
        if T & ~full or popcount(T) % 2:
            continue
        v = [0] * len(keys)
        for c in cells_of(T):
            v = [(x + y) % 2 for x, y in zip(v, par[c])]
        if not any(v):
            N[T] = True
    return N, fac, keys


def sqrt_form(T, fac):
    """kappa, g with prod_{c in T} l_c(F) = kappa g^2 (exact)."""
    kappa = sp.Integer(1)
    exps = {}
    for c in cells_of(T):
        cst, d = fac[c]
        kappa *= cst
        for k, e in d.items():
            exps[k] = exps.get(k, 0) + e
    assert all(e % 2 == 0 for e in exps.values())
    g = sp.Integer(1)
    for k, e in exps.items():
        g *= k ** (e // 2)
    return kappa, sp.expand(g)


def mult_at_point(F, P):
    """Multiplicity of the parametrised curve at the point P (sum over branches)."""
    # two independent linear forms vanishing at P
    basis = [v for v in ((P[1], -P[0], 0), (P[2], 0, -P[0]), (0, P[2], -P[1])) if any(v)]
    forms = []
    for v in basis:
        f = sp.expand(v[0] * F[0] + v[1] * F[1] + v[2] * F[2])
        if f != 0:
            forms.append(f)
    if not forms:
        return None
    g = forms[0]
    for f in forms[1:]:
        g = sp.gcd(g, f)
    if g == 0:
        return None
    return sp.Poly(g, t, u).total_degree()


def class_of(S, F, cell_line=None, check_vertices=True):
    """Coordinates (d, n) of one component C of the preimage on S~ of the curve parametrised by F,
    plus diagnostics.  F must be a birational parametrisation by binary forms without common factor."""
    A = S.A
    e = max(sp.Poly(f, t, u).total_degree() for f in F if f != 0)
    cells = [c for c in A if c != cell_line]
    N, fac, keys = relation_data(cells, F)
    if cell_line is None:
        NW = [T for T in S.W if T in N]
    else:
        cm = mask([cell_line])
        NW = [T for T in S.W if not (T & cm) and T in N]
    k = len(NW) + 1
    m = 8 // k
    assert m * k == 8
    if cell_line is None:
        d = sp.Rational(m * e, 2)
    else:
        d = sp.Rational(m, 4)  # a component of the reduced preimage of a cell line
    out = {"m": m, "e": e, "split": [fmtT(T) for T in NW], "warnings": []}
    n = {}
    for T in S.order:
        kind = S.root[T]
        if kind[0] == "E":
            tm, P = S.nodes[kind[1]]
            if cell_line is None:
                mu = mult_at_point(F, P)
                n[T] = sp.Rational(m * mu, 2)
            else:
                on = lval(cell_line, P) == 0
                n[T] = sp.Rational(m, 4) if on else 0
        else:
            n[T] = 0
    # signs: consistent square roots along C for the split characters
    if NW:
        basis = []
        for T in NW:
            span = {0}
            for b in basis:
                span |= {s ^ b for s in span}
            if T not in span:
                basis.append(T)
        sq = {}
        for T in basis:
            kap, g = sqrt_form(T, fac)
            sq[T] = (kap, g)
        lF = {c: compose(c, F) for c in cells}

        def sigma_num(T, tv, uv):
            # express T as XOR of basis elements
            for r in range(1, len(basis) + 1):
                for comb in itertools.combinations(basis, r):
                    x = 0
                    for b in comb:
                        x ^= b
                    if x == T:
                        val = mp.mpc(1)
                        cnt = {}
                        for b in comb:
                            kap, g = sq[b]
                            val *= mp.sqrt(mp.mpc(kap.p) / kap.q) * evalf(g, tv, uv)
                            for c in cells_of(b):
                                cnt[c] = cnt.get(c, 0) + 1
                        for c, k2 in cnt.items():
                            o = (k2 - (1 if (T >> CELLS.index(c) & 1) else 0))
                            assert o % 2 == 0
                            if o:
                                val /= evalf(lF[c], tv, uv) ** (o // 2)
                        return val
            raise ValueError
        def sigma_safe(T):
            """sqrt(kappa_T) g_T with the sign of the product formula, fixed at a generic parameter value
            (avoids dividing by a cell form that vanishes at an evaluation point)."""
            kap, g = sqrt_form(T, fac)
            t0, u0 = mp.mpf("0.2718281828459045235360287"), mp.mpf("1.1")
            ref = sigma_num(T, t0, u0)
            val = mp.sqrt(mp.mpc(kap.p) / kap.q) * evalf(g, t0, u0)
            sgn = 1 if abs(ref - val) < abs(ref + val) else -1
            assert min(abs(ref - val), abs(ref + val)) < mp.mpf(10) ** -30 * max(1, abs(ref))
            return lambda tv, uv: sgn * mp.sqrt(mp.mpc(kap.p) / kap.q) * evalf(g, tv, uv)

        for T in NW:
            kind = S.root[T]
            if kind[0] != "r":
                continue
            dg = kind[1]
            tot, warn = diag_sum(dg, F, sigma_safe(T), check_vertices)
            out["warnings"] += warn
            if isinstance(tot, tuple):
                # C is a component of M_T^+ (side +1) or M_T^- (side -1): r_T.C = -side * m/2 (Lemma 2.3)
                assert cell_line is None
                n[T] = -tot[1] * sp.Rational(m, 2)
            elif cell_line is None:
                n[T] = sp.Rational(m, 2) * tot
            else:
                n[T] = sp.Rational(m, 4) * tot
    vec = [n[T] for T in S.order]
    out["d"] = d
    out["n"] = vec
    out["pa"] = (d**2 + 2 * d + 4 - sum(x**2 for x in vec)) / 4
    out["self"] = (d**2 - sum(x**2 for x in vec)) / 2
    return out


def evalf(expr, tv, uv):
    return mp.mpc(sp.N(expr.subs({t: tv, u: uv}), 70)) if not isinstance(expr, (int, sp.Integer)) else mp.mpc(int(expr))


_lam_cache = {}


def diag_sum(dg, F, sigma, check_vertices):
    """sum_j eps_j mult_j over the intersections of the curve with the diagonal M (vertices excluded)."""
    M = dg["M"]
    v1, v2, cT = dg["v1"], dg["v2"], dg["cT"]
    muF = sp.expand(M[0] * F[0] + M[1] * F[1] + M[2] * F[2])
    warn = []
    if muF == 0:
        # the curve is the diagonal itself: C lies in M^+ or M^-; return the code None and the side
        tv, uv = mp.mpf("0.3141592653589793238462643383"), mp.mpf(1)
        fnum = [sp.lambdify((t, u), f, "mpmath") for f in F]
        Pt = [mp.mpc(f(tv, uv)) for f in fnum]
        Mx = mp.matrix([[v1[0], v2[0]], [v1[1], v2[1]], [v1[2], v2[2]]])
        sol = mp.lu_solve(Mx.T * Mx, Mx.T * mp.matrix(Pt))
        eps = sigma(tv, uv) / (mp.sqrt(mp.mpc(cT)) * sol[0] * sol[1])
        if abs(eps - 1) < mp.mpf(10) ** -30:
            return ("diagonal", 1), []
        if abs(eps + 1) < mp.mpf(10) ** -30:
            return ("diagonal", -1), []
        raise ValueError(f"eps not +-1 on the diagonal: {eps}")
    cst, fl = sp.factor_list(muF, t, u)
    total = 0
    sc = mp.sqrt(mp.mpc(cT))
    fnum = [sp.lambdify((t, u), f, "mpmath") for f in F]
    for g, mult in fl:
        P = sp.Poly(g, t, u)
        deg = P.total_degree()
        if P.degree(t) == 0:      # g = u (power): the point (1 : 0)
            roots = [(mp.mpf(1), mp.mpf(0))]
        else:
            coeffs = [P.coeff_monomial(t**(deg - i) * u**i) for i in range(deg + 1)]
            rts = mp.polyroots([mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in coeffs], maxsteps=400, extraprec=200)
            roots = [(r, mp.mpf(1)) for r in rts]
        for tv, uv in roots:
            Pt = [mp.mpc(f(tv, uv)) for f in fnum]
            # solve Pt = s v1 + w v2
            Mx = mp.matrix([[v1[0], v2[0]], [v1[1], v2[1]], [v1[2], v2[2]]])
            sol = mp.lu_solve(Mx.T * Mx, Mx.T * mp.matrix(Pt))
            s, w = sol[0], sol[1]
            res = max(abs(Pt[i] - s * v1[i] - w * v2[i]) for i in range(3))
            assert res < mp.mpf(10) ** -40, res
            scale = max(abs(x) for x in Pt)
            if abs(s) < mp.mpf(10) ** -30 * scale or abs(w) < mp.mpf(10) ** -30 * scale:
                # a vertex of the quadrilateral: contributes 0 if the branch is transverse to M
                if mult > 1 and check_vertices:
                    warn.append("tangent or singular branch at a vertex of the diagonal")
                continue
            sg = sigma(tv, uv)
            eps = sg / (sc * s * w)
            if abs(eps - 1) < mp.mpf(10) ** -30:
                total += mult
            elif abs(eps + 1) < mp.mpf(10) ** -30:
                total -= mult
            else:
                raise ValueError(f"eps not +-1: {eps}")
    return total, warn


# --- lattice utilities ------------------------------------------------------------------------------
def dot(x, y):
    """x = (d, n), y = (d', n'):  x.y = d d'/2 - n.n'/2."""
    return sp.Rational(x[0] * y[0], 2) - sum(a * b for a, b in zip(x[1], y[1])) / 2


def translates(S, n):
    """Coordinates n of the eight translates g C (g in G'): rho_T -> chi_T(g) rho_T, chi_T(lambda_c) = -1 iff
    c in T.  Returns the distinct vectors."""
    out = {tuple(n)}
    for c in S.A:
        cm = mask([c])
        out.add(tuple(-x if (T & cm and S.root[T][0] == "r") else x for x, T in zip(n, S.order)))
    return sorted(out)


def lattice_disc(S, vecs):
    """Discriminant of the lattice spanned by K, the seven roots and the classes (d, n) in vecs."""
    import flint
    rows = [[2] + [0] * 7] + [[0] * (i + 1) + [2] + [0] * (6 - i) for i in range(7)]
    for d, n in vecs:
        row = [d] + [-x for x in n]
        assert all(sp.Rational(x).q == 1 for x in row), row
        rows.append([int(x) for x in row])
    assert all(len(r) == 8 for r in rows), [r for r in rows if len(r) != 8][:2]
    H = flint.fmpz_mat(rows).hnf()
    B = sp.Matrix([[int(H[i, j]) for j in range(8)] for i in range(H.nrows()) if any(int(H[i, j]) for j in range(8))])
    G = sp.diag(sp.Rational(1, 2), *[sp.Rational(-1, 2)] * 7)
    gram = B * G * B.T
    return gram.det(), B
