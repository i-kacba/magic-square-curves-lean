"""Square-class data of a rational plane curve against a cell set A, and its twist classes on the
Campedelli quotients S_A^L.

For a curve Gamma over Q with a birational parametrisation (m, S, D) = (f0, f1, f2)(t, u) (binary forms
over Z, no common factor), and a cell set A not containing a cell line equal to Gamma:

  N      = { T in E : prod_{c in T} l_c is a constant times a square on Gamma }  (E = even subsets of A),
  kappa  : N -> Q*/Q*^2, the constant,
  B, r   : number of branch places and rank (Theorem C1 of search/low-degree/REPORT.md),
  genus  : 1 + 2^(r-2)(B-4) of each lifted component (0 if r = 0).

If Gamma is a cell line l_c = 0 with c in A, the cell c is dropped (as in carlson/v7_lifts_7_8.py) and
E means the even subsets of A minus c.

For an admissible Fano structure L on A (campedelli.py):
  * the image of the lift in S_A^L is defined over Q iff kappa is trivial on N cap W_L;
  * if so, the twist of the lift is kappa on N / (N cap W_L), a subgroup of E / W_L = Hom(H_L, F_2)^dual;
    when N + W_L = E it is a full twist class delta in H_L (x) Q*/Q*^2, written (h_{-1}, h_2, h_3, ...)
    with h_p in H_L (0 or a Fano line) such that d_c = prod_{p : c in h_p} p.
All exact (sympy factorisation over Q).
"""
import sympy as sp

from campedelli import CELLS, IDX, mask, cells_of, popcount, span, W_of, admissible_structures

t, u = sp.symbols("t u")


def sqfree(q):
    """Squarefree integer representing the class of the non-zero rational q."""
    q = sp.Rational(q)
    n = q.p * q.q
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


def sqprod(a, b):
    return sqfree(sp.Integer(a) * sp.Integer(b))


def primes_of(s):
    out = []
    if s < 0:
        out.append(-1)
    out += sorted(sp.factorint(abs(s)).keys())
    return out


def cell_value(c, F):
    return sp.expand(F[0] + c[0] * F[1] + c[1] * F[2])


def analyse(A, F, cell_line=None):
    """A: list of cells; F: (f0, f1, f2) binary forms in t, u over Q.  Returns a dict."""
    cells = [c for c in A if c != cell_line]
    mult = {}
    const = {}
    for c in cells:
        val = cell_value(c, F)
        assert val != 0, ("cell vanishes identically", c)
        cst, facs = sp.factor_list(val, t, u)
        lc = sp.Rational(cst)
        for g, e in facs:
            P = sp.Poly(g, t, u)
            cont, prim = P.primitive()
            sgn = 1
            if prim.LC() < 0:
                prim = -prim
                sgn = -1
            lc *= (sp.Rational(cont) * sgn) ** e
            key = prim.as_expr()
            mult.setdefault(key, {})[c] = mult.setdefault(key, {}).get(c, 0) + e
        # check
        prod = lc
        for key, d in mult.items():
            if c in d:
                prod *= key ** d[c]
        assert sp.expand(prod - val) == 0
        const[c] = lc
    factors = list(mult)
    # parity vector of each cell over the factors (a bitmask over factor indices), and degree of each factor
    par = {c: sum(((mult[g].get(c, 0) % 2) << k) for k, g in enumerate(factors)) for c in cells}
    # branch places: factor g is a branch place set iff the parity of v_g(l_c) is not constant over c
    B = 0
    for k, g in enumerate(factors):
        vals = {par[c] >> k & 1 for c in cells}
        if len(vals) > 1:
            B += sp.Poly(g, t, u).total_degree()  # number of geometric points (distinct roots of g)
    # E: even subsets of cells
    allm = mask(cells)
    E = [x for x in range(1 << 9) if x & ~allm == 0 and popcount(x) % 2 == 0]
    N = []
    kappa = {}
    for T in E:
        pv = 0
        k = 1
        for c in cells_of(T):
            pv ^= par[c]
            k *= const[c]
        if pv == 0:
            N.append(T)
            kappa[T] = sqfree(k)
    dimE = len(cells) - 1
    dimN = len(N).bit_length() - 1
    r = dimE - dimN
    genus = 0 if r == 0 else (1 + 2 ** (r - 2) * (B - 4) if r >= 2 else (B - 2) // 2)
    if r == 1:
        genus = (B - 2) // 2  # double cover of P^1 branched at B points
    return {"cells": cells, "N": N, "kappa": kappa, "B": B, "r": r, "genus": genus, "const": const}


def lift_genus(B, r):
    if r == 0:
        return 0
    return 1 + 2 ** (r - 2) * (B - 4) if r >= 2 else (B - 2) // 2


def twist_analysis(A, res):
    """For each admissible Fano structure on A: is the lift a Q-curve on S_A^L, and its twist."""
    out = []
    Nset = set(res["N"])
    cells = res["cells"]
    dropped = [c for c in A if c not in cells]
    for s in admissible_structures(A):
        W = W_of(A, s["lines"])
        if dropped:
            c0 = dropped[0]
            Wc = {T for T in W if not (T >> IDX[c0] & 1)}
        else:
            Wc = W
        NW = Nset & Wc
        bad = {T: res["kappa"][T] for T in NW if res["kappa"][T] != 1}
        full = len(span(list(Nset) + list(W))) == 2 ** (len(A) - 1)
        entry = {"lines": s["lines"], "Q_curve": not bad, "full": full, "obstruction_in_W": bad}
        if not bad and full:
            # delta in H_L (x) Q*/Q*^2: d_c with prod_T d_c = kappa(T) on N, = 1 on W
            entry["delta"] = solve_delta(A, s["lines"], Nset | set(W), res["kappa"], W)
        out.append(entry)
    return out


def solve_delta(A, lines, NW, kappa, W):
    """Return d: cell -> squarefree class, normalised d_{A[0]} = 1, with prod_T d = kappa(T) (T in N), 1 (T in W).
    Solved prime by prime over F_2."""
    vals = dict(kappa)
    for T in W:
        vals.setdefault(T, 1)
    primes = sorted({p for v in vals.values() for p in primes_of(v)})
    d = {c: 1 for c in A}
    for p in primes:
        rows = [(T, 1 if p in primes_of(v) else 0) for T, v in vals.items()]
        sol = solve_f2(A, rows)
        for c in A:
            if sol[c]:
                d[c] *= p
    return d


def solve_f2(A, rows):
    """Solve sum_{c in T} x_c = bit for all (T, bit), with x_{A[0]} = 0."""
    n = len(A)
    idx = {c: k for k, c in enumerate(A)}
    eqs = []
    for T, bit in rows:
        v = 0
        for c in cells_of(T):
            v |= 1 << idx[c]
        eqs.append((v, bit))
    eqs.append((1, 0))  # x_{A[0]} = 0
    # Gaussian elimination
    piv = {}
    for v, b in eqs:
        for k in sorted(piv, reverse=True):
            if v >> k & 1:
                v ^= piv[k][0]
                b ^= piv[k][1]
        if v == 0:
            assert b == 0, "inconsistent"
            continue
        k = v.bit_length() - 1
        # reduce existing
        for kk in list(piv):
            if piv[kk][0] >> k & 1:
                piv[kk] = (piv[kk][0] ^ v, piv[kk][1] ^ b)
        piv[k] = (v, b)
    assert len(piv) == n, "underdetermined"
    sol = {}
    for k, (v, b) in piv.items():
        assert v == 1 << k
        sol[A[k]] = b
    return sol


def delta_decomposition(A, lines, d):
    """Write d (cell -> squarefree) as sum over primes p of h_p (x) p with h_p in H_L (0 or a Fano line,
    up to complement).  Returns {p: frozenset of cells or None}."""
    primes = sorted({p for v in d.values() for p in primes_of(v)})
    out = {}
    for p in primes:
        supp = mask([c for c in A if p in primes_of(d[c])])
        full = mask(A)
        cand = None
        for l in lines:
            if supp == l or supp == full ^ l:
                cand = l
        if supp == 0 or supp == full:
            cand = 0
        assert cand is not None, ("not in H_L", p, cells_of(supp))
        out[p] = cand
    return out
