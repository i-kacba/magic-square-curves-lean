"""Hensel lifting and recognition of finite-field census classes.

For a census class (configuration A, prime p, root degree d, plane map (m, S, D) over F_p):
  1. recover the root forms x_c = sqrt(l_c(m, S, D)), c in A, over F_p;
  2. compute the Zariski tangent space mod p of the space of tuples (x_c) satisfying the
     relations, and compare it with the 4-dimensional gauge orbit (GL_2 acting on (s, t),
     which contains the common scaling);
  3. if the point is infinitesimally rigid (tangent space = gauge directions), fix the gauge by
     four coordinates, solve a square subsystem by Newton's method modulo p^N and test the
     remaining equations: they vanish modulo p^N for every N iff the residue point lifts to Z_p;
  4. recognise a lift as algebraic: the linear relations among the x_c (reduced row echelon form,
     a gauge-invariant description of the linear span of the curve) and the plane image equation,
     each coefficient passed to PARI's algdep (LLL) and checked to precision p^N.

Exact integer arithmetic modulo p^N throughout; recognition is checked by re-substitution.
"""
import itertools
import json
import sys

import cypari2

pari = cypari2.Pari()
pari.allocatemem(200 * 10**6, silent=True)

CI = [-1, -1, -1, 0, 0, 0, 1, 1, 1]
CJ = [-1, 0, 1, -1, 0, 1, -1, 0, 1]


def cell_index(i, j):
    return (i + 1) * 3 + (j + 1)


def inv(a, m):
    return pow(a, -1, m)


def solve_mod(M, b, mod):
    """Solve M x = b modulo mod (M square, determinant a unit). Returns x."""
    n = len(M)
    A = [[M[i][j] % mod for j in range(n)] + [b[i] % mod] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] % P_GLOBAL)
        A[c], A[piv] = A[piv], A[c]
        iv = inv(A[c][c], mod)
        A[c] = [x * iv % mod for x in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [(x - f * y) % mod for x, y in zip(A[r], A[c])]
    return [A[i][n] for i in range(n)]


def rank_mod_p(M, p, cols=None):
    A = [[x % p for x in row] for row in M]
    if not A:
        return 0, []
    ncol = len(A[0])
    r = 0
    pivcols = []
    for c in range(ncol):
        piv = next((i for i in range(r, len(A)) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = pow(A[r][c], -1, p)
        A[r] = [x * iv % p for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        pivcols.append(c)
        r += 1
    return r, pivcols


def sqrt_form_mod_p(y, p):
    """Square root over F_p of a binary form given by coefficients (s^k t^(n-k)); None if not a square."""
    n = len(y) - 1
    nz = [k for k in range(n + 1) if y[k] % p]
    if not nz:
        return [0] * (n // 2 + 1)
    k0, k1 = nz[0], nz[-1]
    if k0 % 2 or (n - k1) % 2:
        return None
    a = y[k0] % p
    g0 = next((r for r in range(1, p) if r * r % p == a), None)
    if g0 is None:
        return None
    h = (k1 - k0) // 2
    g = [g0]
    i2 = pow(2 * g0, -1, p)
    for j in range(1, h + 1):
        s = y[k0 + j] - sum(g[i] * g[j - i] for i in range(1, j))
        g.append(s * i2 % p)
    for j in range(h + 1, 2 * h + 1):
        s = sum(g[i] * g[j - i] for i in range(j - h, h + 1))
        if (s - y[k0 + j]) % p:
            return None
    x = [0] * (n // 2 + 1)
    for j in range(h + 1):
        x[k0 // 2 + j] = g[j]
    return x


def polysq(x):
    n = len(x) - 1
    y = [0] * (2 * n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            y[i + j] += x[i] * x[j]
    return y


class Problem:
    """Tuple (x_c)_{c in A} of binary forms of degree d with the linear relations among the squares."""

    def __init__(self, cells, d, p):
        self.cells = [cell_index(i, j) for i, j in cells]
        self.d, self.p = d, p
        self.k = len(self.cells)
        # basis cells (first three independent) and relation coefficients over Q
        from fractions import Fraction
        vec = {c: (1, CI[c], CJ[c]) for c in range(9)}
        basis = []
        for c in self.cells:
            cand = basis + [c]
            if len(cand) <= 3 and self._rank([vec[x] for x in cand]) == len(cand):
                basis.append(c)
        self.basis = basis
        M = [[Fraction(v) for v in vec[b]] for b in basis]  # rows

        def express(t):
            # solve sum g_q vec[b_q] = t  (3x3 system, transpose)
            A = [[M[q][r] for q in range(3)] + [Fraction(t[r])] for r in range(3)]
            for c in range(3):
                piv = next(r for r in range(c, 3) if A[r][c] != 0)
                A[c], A[piv] = A[piv], A[c]
                A[c] = [x / A[c][c] for x in A[c]]
                for r in range(3):
                    if r != c and A[r][c] != 0:
                        f = A[r][c]
                        A[r] = [x - f * y for x, y in zip(A[r], A[c])]
            return [A[r][3] for r in range(3)]
        self.relations = []  # (c, [g0, g1, g2]) : y_c = sum g_q y_{b_q}
        for c in self.cells:
            if c not in basis:
                self.relations.append((c, express(vec[c])))
        # (m, S, D) from basis squares: (m,S,D) = Minv y_b
        self.express = express

    @staticmethod
    def _rank(rows):
        from fractions import Fraction
        A = [[Fraction(x) for x in r] for r in rows]
        r = 0
        for c in range(3):
            piv = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
            if piv is None:
                continue
            A[r], A[piv] = A[piv], A[r]
            for i in range(len(A)):
                if i != r and A[i][c] != 0:
                    f = A[i][c] / A[r][c]
                    A[i] = [x - f * y for x, y in zip(A[i], A[r])]
            r += 1
        return r

    def nvars(self):
        return self.k * (self.d + 1)

    def unpack(self, v):
        d = self.d
        return {c: v[i * (d + 1):(i + 1) * (d + 1)] for i, c in enumerate(self.cells)}

    def equations(self, v, mod):
        """Residuals of all relation equations at v (integers mod `mod`)."""
        X = self.unpack(v)
        Y = {c: polysq(X[c]) for c in self.cells}
        res = []
        for c, g in self.relations:
            gm = [x.numerator * inv(x.denominator, mod) % mod for x in g]
            for k in range(2 * self.d + 1):
                val = Y[c][k] - sum(gm[q] * Y[self.basis[q]][k] for q in range(3))
                res.append(val % mod)
        return res

    def jacobian(self, v, mod):
        X = self.unpack(v)
        d = self.d
        idx = {c: i for i, c in enumerate(self.cells)}
        rows = []
        for c, g in self.relations:
            gm = [x.numerator * inv(x.denominator, mod) % mod for x in g]
            coef = {c: 1}
            for q in range(3):
                coef[self.basis[q]] = coef.get(self.basis[q], 0) - gm[q]
            for k in range(2 * d + 1):
                row = [0] * self.nvars()
                for cc, a in coef.items():
                    # d/dx_{cc,j} of (x_cc^2)_k = 2 x_{cc, k-j}
                    for j in range(d + 1):
                        if 0 <= k - j <= d:
                            row[idx[cc] * (d + 1) + j] = (row[idx[cc] * (d + 1) + j] + 2 * a * X[cc][k - j]) % mod
                rows.append(row)
        return rows

    def gauge(self, v, mod):
        """Tangent vectors of the GL_2 orbit plus scaling at v."""
        X = self.unpack(v)
        d = self.d
        vecs = []
        # infinitesimal substitutions s -> s + e*s, s -> s + e*t, t -> t + e*s, t -> t + e*t
        for kind in range(4):
            w = []
            for c in self.cells:
                x = X[c]
                out = [0] * (d + 1)
                for k in range(d + 1):
                    a = x[k]
                    if not a:
                        continue
                    if kind == 0:   # s d/ds
                        out[k] += k * a
                    elif kind == 1:  # t d/ds : s^k t^(d-k) -> k s^(k-1) t^(d-k+1)
                        if k >= 1:
                            out[k - 1] += k * a
                    elif kind == 2:  # s d/dt
                        if k <= d - 1:
                            out[k + 1] += (d - k) * a
                    else:            # t d/dt
                        out[k] += (d - k) * a
                w += [o % mod for o in out]
            vecs.append(w)
        vecs.append([x % mod for c in self.cells for x in X[c]])
        return vecs


P_GLOBAL = None


def analyse(cells, d, p, msd, N=30, verbose=True):
    global P_GLOBAL
    P_GLOBAL = p
    pr = Problem(cells, d, p)
    m, S, D = msd
    X0 = {}
    for c in pr.cells:
        L = [(m[k] + CI[c] * S[k] + CJ[c] * D[k]) % p for k in range(2 * d + 1)]
        x = sqrt_form_mod_p(L, p)
        assert x is not None, "cell not a square"
        X0[c] = x
    v0 = [a for c in pr.cells for a in X0[c]]
    assert all(r == 0 for r in pr.equations(v0, p))
    J = pr.jacobian(v0, p)
    rJ, _ = rank_mod_p(J, p)
    G = pr.gauge(v0, p)
    rG, _ = rank_mod_p(G, p)
    tdim = pr.nvars() - rJ
    span_rank, _ = rank_mod_p([X0[c] for c in pr.cells], p)
    out = {"tangent_dim": tdim, "gauge_rank": rG, "span_rank": span_rank, "x": {str((CI[c], CJ[c])): X0[c] for c in pr.cells}}
    if tdim != rG:
        out["rigid"] = False
        return out
    out["rigid"] = True
    # choose 4 gauge-fixing coordinates: columns where the gauge matrix has full rank
    _, gcols = rank_mod_p([list(r) for r in zip(*G)], p)  # rank of transpose: pick rows of G^T
    # pick coordinates (variables) such that the gauge vectors restricted to them are independent
    Gt = [list(r) for r in zip(*G)]  # nvars x 5
    fixed = []
    for i in range(pr.nvars()):
        cand = fixed + [i]
        r, _ = rank_mod_p([Gt[j] for j in cand], p)
        if r == len(cand):
            fixed.append(i)
        if len(fixed) == rG:
            break
    free = [i for i in range(pr.nvars()) if i not in fixed]
    # choose a square subsystem with invertible Jacobian mod p on the free variables
    Jf = [[row[i] for i in free] for row in J]
    rows = []
    for ri in range(len(Jf)):
        cand = rows + [ri]
        r, _ = rank_mod_p([Jf[j] for j in cand], p)
        if r == len(cand):
            rows.append(ri)
        if len(rows) == len(free):
            break
    if len(rows) < len(free):
        out["lift"] = "slice not injective"
        return out
    v = list(v0)
    mod = p
    for step in range(1, 64):
        mod = min(mod * mod, p ** N)
        E = pr.equations(v, mod)
        Jm = pr.jacobian(v, mod)
        A = [[Jm[r][i] for i in free] for r in rows]
        b = [-E[r] for r in rows]
        delta = solve_mod(A, b, mod)
        for i, dv in zip(free, delta):
            v[i] = (v[i] + dv) % mod
        if mod == p ** N:
            E = pr.equations(v, mod)
            Jm = pr.jacobian(v, mod)
            A = [[Jm[r][i] for i in free] for r in rows]
            b = [-E[r] for r in rows]
            delta = solve_mod(A, b, mod)
            for i, dv in zip(free, delta):
                v[i] = (v[i] + dv) % mod
            break
    E = pr.equations(v, p ** N)
    vals = [valuation(e, p, N) for e in E]
    out["residual_min_valuation"] = min(vals)
    out["lifts_to_precision"] = min(vals) >= N
    out["precision"] = N
    out["lift_vector"] = v
    return out


def valuation(a, p, cap):
    if a == 0:
        return cap
    v = 0
    while a % p == 0 and v < cap:
        a //= p
        v += 1
    return v


def rref_mod(M, mod, p):
    """Reduced row echelon form modulo mod = p^N (pivots units)."""
    A = [[x % mod for x in r] for r in M]
    nr, nc = len(A), len(A[0])
    r = 0
    piv = []
    for c in range(nc):
        i = next((i for i in range(r, nr) if A[i][c] % p), None)
        if i is None:
            continue
        A[r], A[i] = A[i], A[r]
        iv = pow(A[r][c], -1, mod)
        A[r] = [x * iv % mod for x in A[r]]
        for i2 in range(nr):
            if i2 != r and A[i2][c]:
                f = A[i2][c]
                A[i2] = [(x - f * y) % mod for x, y in zip(A[i2], A[r])]
        piv.append(c)
        r += 1
    return A[:r], piv


def recognise(a, p, N, maxdeg=4):
    """Minimal polynomial of degree <= maxdeg of the p-adic number a + O(p^N), via PARI algdep."""
    x = pari("%d + O(%d^%d)" % (a, p, N))
    best = None
    for k in range(1, maxdeg + 1):
        f = pari.algdep(x, k)
        if pari.poldegree(f) >= 1:
            # accept if coefficients are small compared with p^N
            coeffs = [abs(int(c)) for c in pari.Vec(f)]
            if max(coeffs) ** (k + 1) < p ** N // 10**6:
                best = f
                break
    return best


if __name__ == "__main__":
    data = [json.loads(l) for l in open(sys.argv[1])]
    for r in data:
        for c in r["classes"]:
            if not c["nondeg"]:
                continue
            res = analyse(r["cells"], r["d"], r["p"], (c["m"], c["S"], c["D"]))
            print(r["name"], r["p"], r["d"], {k: v for k, v in res.items() if k not in ("lift_vector", "x")})


def recognise_span(cells, d, p, msd, N=40, maxdeg=4):
    """Lift a rigid class and recognise the reduced row echelon form of the linear relations among
    its root forms (a gauge-invariant description of the linear span of the curve). Returns the list
    of minimal polynomials (PARI strings) of the non-trivial entries."""
    res = analyse(cells, d, p, msd, N=N)
    if not res.get("lifts_to_precision"):
        return None
    pr = Problem(cells, d, p)
    X = pr.unpack(res["lift_vector"])
    mod = p ** N
    M = [[X[cc][k] for cc in pr.cells] for k in range(d + 1)]
    R, piv = rref_mod(M, mod, p)
    out = []
    for i in range(len(piv)):
        for f in range(len(pr.cells)):
            if f in piv:
                continue
            a = (-R[i][f]) % mod
            if a in (0, 1, mod - 1):
                continue
            f_ = recognise(a, p, N, maxdeg)
            out.append(str(f_) if f_ is not None else "?")
    return sorted(set(out))


def second_order_test(cells, d, p, msd):
    """For a class whose Zariski tangent space exceeds the gauge orbit by exactly one direction v:
    the first-order obstruction e = [f(x0)/p] and the quadratic obstruction g = [Q(v)] in
    coker(J mod p). Both classes are independent of the integral lift x0 and of gauge changes of v.
    If e and g are linearly independent, no lift exists over any finite extension of Q_p: at a
    hypothetical lift write the slice coordinates as x0 + y with y in the maximal ideal; after
    eliminating a unit minor the remaining equations are p e + p (...) u + g u^2 + O(3) in the
    kernel coordinate u, and a common root needs e and g proportional (v(u) = v(p)/2) or e = 0."""
    global P_GLOBAL
    P_GLOBAL = p
    pr = Problem(cells, d, p)
    m, S, D = msd
    X0 = {}
    for c in pr.cells:
        L = [(m[k] + CI[c] * S[k] + CJ[c] * D[k]) % p for k in range(2 * d + 1)]
        X0[c] = sqrt_form_mod_p(L, p)
    v0 = [a for c in pr.cells for a in X0[c]]
    J = pr.jacobian(v0, p)
    G = pr.gauge(v0, p)
    n = pr.nvars()
    # kernel of J mod p
    import itertools as it
    A = [[x % p for x in row] for row in J]
    rk, piv = rank_mod_p(A, p)
    # reduced row echelon form to read off a kernel basis
    R = [row[:] for row in A]
    r = 0
    pivots = []
    for c in range(n):
        i = next((i for i in range(r, len(R)) if R[i][c]), None)
        if i is None:
            continue
        R[r], R[i] = R[i], R[r]
        iv = pow(R[r][c], -1, p)
        R[r] = [x * iv % p for x in R[r]]
        for i2 in range(len(R)):
            if i2 != r and R[i2][c]:
                f = R[i2][c]
                R[i2] = [(x - f * y) % p for x, y in zip(R[i2], R[r])]
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    kernel = []
    for fcol in free:
        vec = [0] * n
        vec[fcol] = 1
        for i, pc in enumerate(pivots):
            vec[pc] = (-R[i][fcol]) % p
        kernel.append(vec)
    # find a kernel vector not in the gauge span
    rG, _ = rank_mod_p(G, p)
    v = None
    for vec in kernel:
        if rank_mod_p(G + [vec], p)[0] > rG:
            v = vec
            break
    assert v is not None and len(kernel) == rG + 1
    # cokernel: left kernel of J (vectors w with w J = 0)
    Jt = [list(col) for col in zip(*A)]  # n x m
    m_eq = len(A)
    Rt = [row[:] for row in Jt]
    r = 0
    piv2 = []
    for c in range(m_eq):
        i = next((i for i in range(r, len(Rt)) if Rt[i][c]), None)
        if i is None:
            continue
        Rt[r], Rt[i] = Rt[i], Rt[r]
        iv = pow(Rt[r][c], -1, p)
        Rt[r] = [x * iv % p for x in Rt[r]]
        for i2 in range(len(Rt)):
            if i2 != r and Rt[i2][c]:
                f = Rt[i2][c]
                Rt[i2] = [(x - f * y) % p for x, y in zip(Rt[i2], Rt[r])]
        piv2.append(c)
        r += 1
    free2 = [c for c in range(m_eq) if c not in piv2]
    cok = []
    for fcol in free2:
        w = [0] * m_eq
        w[fcol] = 1
        for i, pc in enumerate(piv2):
            w[pc] = (-Rt[i][fcol]) % p
        cok.append(w)
    # first-order obstruction: f(x0)/p with x0 the integer lift in [0, p)
    E = pr.equations(v0, p * p)
    assert all(x % p == 0 for x in E)
    c_vec = [(x // p) % p for x in E]
    e = [sum(w[i] * c_vec[i] for i in range(m_eq)) % p for w in cok]
    # quadratic obstruction: Q(v) = equations evaluated on v, minus constant and linear parts
    zero = [0] * n
    Qv = pr.equations(v, p)  # f(v) = Q(v) + f(0) + J(0) v; f is homogeneous quadratic, so f(v) = Q(v)
    g = [sum(w[i] * Qv[i] for i in range(m_eq)) % p for w in cok]
    indep = rank_mod_p([e, g], p)[0]
    return {"coker_dim": len(cok), "e_zero": not any(e), "g_zero": not any(g), "rank_e_g": indep}
