"""Exact sieve for ramification profiles (hourglass track, PART2.md §1; used by profiles_ab.py).

A curve of bidegree (a, b) (x1 of degree a, x2 of degree b) is F(u1, u2) = sum c_ij u1^i u2^j, i <= b, j <= a.
A profile prescribes, for every branch value beta of u1, the branches of the curve over beta that lie over branch
values beta' of u2 (crossings) with local degrees (e1, e2); likewise over the u2-branch values.  This gives
conditions that are LINEAR in the coefficients c_ij:
  (L1) F(beta, u2) is divisible by prod (u2 - beta')^(sum of e1 over the branches at (beta, beta'));
  (L2) F(u1, beta') is divisible by prod (u1 - beta)^(sum of e2 over the branches at (beta, beta'));
  (L3) at a crossing point of multiplicity mu = sum over its branches of min(e1, e2), every partial derivative of
       order < mu vanishes.
and one inequality, the delta-invariant bound
  (D)  sum over crossing points of [sum mu_i (mu_i - 1)/2 + sum_{i<j} mu_i mu_j] <= (a - 1)(b - 1) - g(C).
A profile is excluded if (D) fails or if the linear system (L1)-(L3) has only the zero solution.  Exact linear algebra
over Q(omega) (all branch values of 7f and 7a lie in Q(omega)).  `sieve(name, a, b, genus, profile)` returns None
if the profile is excluded, else the dimension of the solution space and, if it is at most 3, a basis (a necessary
test only: a non-zero solution can still be reducible or have other singularities).
"""
from fractions import Fraction as Fr
from math import comb
from itertools import combinations

class W:
    """a + b omega, omega^2 = -1 - omega"""
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def __add__(s, o): o = o if isinstance(o, W) else W(o); return W(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return W(-s.a, -s.b)
    def __sub__(s, o): return s + (-(o if isinstance(o, W) else W(o)))
    def __mul__(s, o):
        o = o if isinstance(o, W) else W(o)
        return W(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a - s.b * o.b)
    __rmul__ = __mul__
    def inv(s):
        n = s.a * s.a - s.a * s.b + s.b * s.b
        return W((s.a - s.b) / n, -s.b / n)
    def iszero(s): return s.a == 0 and s.b == 0
    def __pow__(s, k):
        r = W(1)
        for _ in range(k): r = r * s
        return r

VAL = {'0': W(0), '1': W(1), '-1': W(-1), 'w': W(0, 1), 'w2': W(-1, -1), 'oo': None}

def rref(rows, n):
    rows = [list(r) for r in rows]; rk = 0; col = 0; piv_cols = []
    while rk < len(rows) and col < n:
        piv = next((i for i in range(rk, len(rows)) if not rows[i][col].iszero()), None)
        if piv is None: col += 1; continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        iv = rows[rk][col].inv(); rows[rk] = [x * iv for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and not rows[i][col].iszero():
                f = rows[i][col]; rows[i] = [x - f * y for x, y in zip(rows[i], rows[rk])]
        piv_cols.append(col); rk += 1; col += 1
    return rk, rows[:rk], piv_cols

def rank(rows, n): return rref(rows, n)[0]

def kernel(rows, n):
    rk, R, pc = rref(rows, n)
    free = [c for c in range(n) if c not in pc]; basis = []
    for f in free:
        v = [W(0)] * n; v[f] = W(1)
        for r, c in zip(R, pc): v[c] = -r[f]
        basis.append(v)
    return basis

def conditions(a, b, cross, B1keys, B2keys, swap):
    """cross: dict (beta, beta') -> list of (e1, e2).  Unknowns c_ij, i <= b (u1-degree), j <= a (u2-degree)."""
    idx = [(i, j) for i in range(b + 1) for j in range(a + 1)]
    n = len(idx); rows = []
    def deriv_row(p, q, r, s):
        # coefficient of the (r, s) Hasse derivative at the chart point (p, q); None = the point at infinity
        row = []
        for (i, j) in idx:
            ii = (b - i) if p is None else i
            jj = (a - j) if q is None else j
            pp = W(0) if p is None else p
            qq = W(0) if q is None else q
            if ii < r or jj < s: row.append(W(0)); continue
            row.append(comb(ii, r) * comb(jj, s) * (pp ** (ii - r)) * (qq ** (jj - s)))
        return row
    for (be, bp), brs in cross.items():
        p, q = VAL[be], VAL[bp]
        k1 = sum(e1 for e1, e2 in brs)          # intersection multiplicity with the vertical line u1 = beta
        k2 = sum(e2 for e1, e2 in brs)          # with the horizontal line u2 = beta'
        mu = sum(min(e1, e2) for e1, e2 in brs)
        for s in range(k1): rows.append(deriv_row(p, q, 0, s))      # (L1): d^s/du2^s F(beta, beta') = 0
        for r in range(k2): rows.append(deriv_row(p, q, r, 0))      # (L2)
        for t in range(mu):                                          # (L3)
            for r in range(t + 1): rows.append(deriv_row(p, q, r, t - r))
    return rows, n

def delta_lower(cross):
    d = 0
    for brs in cross.values():
        mus = [min(e1, e2) for e1, e2 in brs]
        d += sum(m * (m - 1) // 2 for m in mus) + sum(x * y for x, y in combinations(mus, 2))
    return d

def sieve(a, b, genus, pts):
    """pts: the u1-fibre points (beta, e1, beta' or None, e2) of a profile of bidegree (a, b)"""
    cross = {}
    for (be, e1, bp, e2) in pts:
        if bp is not None: cross.setdefault((be, bp), []).append((e1, e2))
    if delta_lower(cross) > (a - 1) * (b - 1) - genus: return None
    rows, n = conditions(a, b, cross, None, None, False)
    basis = kernel(rows, n)
    if not basis: return None
    out = dict(dim=len(basis))
    if len(basis) <= 3:   # F = sum t_k basis_k; coefficient of u1^i u2^j as [x, y] meaning x + y omega
        idx = [(i, j) for i in range(b + 1) for j in range(a + 1)]
        out['basis'] = [{f"{i},{j}": [str(x.a), str(x.b)] for (i, j), x in zip(idx, v) if not x.iszero()}
                        for v in basis]
    return out
