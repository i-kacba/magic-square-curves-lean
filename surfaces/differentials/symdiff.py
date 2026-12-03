"""Symmetric differentials on the resolved k-square surfaces X_A, one character of the covering group at a time.

Setting (see REPORT.md, Lemma 1).  A is a set of square cells, G_A = {+-1}^A / +-1, and the characters of G_A are
the even subsets T of A.  A chi_T-eigen symmetric m-differential is

    omega_T = prod_{c in T} z_c * N(x; x cross dx) / prod_{c in A} l_c(x)^{P_c},

N in (Q[x, w] / (x . w)) of bidegree (a, m), with P_c = floor((m+1)/2) for c in T, floor(m/2) for c in A \\ T, and
a = sum_c P_c - 2m - |T|/2.  It is regular on the minimal resolution of X_A iff
  (L) along every line l_c, c in A, in a chart (f, s) with f = l_c/L0:  ord_f N_j >= P_c - floor(j/2)       (c not in T)
                                                                        ord_f N_j >= P_c - floor((j+1)/2)   (c in T),
      N_j the coefficient of df^j ds^(m-j);
  (E) over every triple point whose grid line {P, M, Q} lies in A, in the blow-up chart l_P = t^2 l_c0,
      l_Q = t^2 s^2 l_c0 (c0 in A off the grid line):  ord_t N_k >= 2(P_P + P_M + P_Q) - |T cap {P, M, Q}|
      for every coefficient N_k of dt^(m-k) ds^k.
Nothing else is needed (released lines: no pole allowed and none possible; all other points are smooth points of X_A).

Conditions are polynomial identities in the chart parameter s; they are imposed at sample values of s.  Ranks are
computed modulo a prime p: the dimension of the solution space mod p bounds the dimension over Q from above, so a
zero is a proof.  Using a SUBSET of the conditions (fewer samples) also gives an upper bound; `solve` first uses a
few samples and adds the full set only when the bound is not already 0.
"""
import json
import os
from itertools import combinations

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
CENTRE = (0, 0)
P_DEFAULT = 268435399  # largest prime below 2^28: products of two residues stay below 2^56


def grid_lines():
    out = []
    for P in CELLS:
        for Q in CELLS:
            if P < Q:
                s = (P[0] + Q[0], P[1] + Q[1])
                if s[0] % 2 == 0 and s[1] % 2 == 0:
                    M = (s[0] // 2, s[1] // 2)
                    if M != P and M != Q:
                        out.append((P, M, Q))
    assert len(out) == 8
    return out


def load_configurations():
    local = os.path.join(HERE, "configurations.json")  # a copy shipped with a remote job
    path = local if os.path.exists(local) else os.path.join(HERE, "..", "invariants", "configurations.json")
    with open(path) as fh:
        d = json.load(fh)
    return {c["name"]: [tuple(x) for x in c["cells"]] for c in d["configurations"]}


BOARD_GROUP = [
    lambda c: c, lambda c: (-c[0], c[1]), lambda c: (c[0], -c[1]), lambda c: (-c[0], -c[1]),
    lambda c: (c[1], c[0]), lambda c: (-c[1], c[0]), lambda c: (c[1], -c[0]), lambda c: (-c[1], -c[0]),
]


def character_orbits(A):
    """Even subsets T of A up to the stabiliser of A in the 8 board symmetries: list of (T, orbit size)."""
    Aset = set(A)
    stab = [g for g in BOARD_GROUP if {g(c) for c in A} == Aset]
    seen = {}
    for k in range(0, len(A) + 1, 2):
        for T in combinations(sorted(A), k):
            key = min(tuple(sorted(g(c) for c in T)) for g in stab)
            seen.setdefault(key, set()).add(tuple(sorted(T)))
    return [(key, len(v)) for key, v in sorted(seen.items(), key=lambda kv: (len(kv[0]), kv[0]))]


def pole_orders(A, T, m, logD=()):
    """Pole exponents in the denominator; cells in logD (released cells) get logarithmic poles of order <= m."""
    P = {c: ((m + 1) // 2 if c in T else m // 2) for c in A}
    P.update({c: m for c in logD})
    return P


def degree_a(A, T, m, logD=()):
    P = pole_orders(A, T, m, logD)
    return sum(P.values()) - 2 * m - len(T) // 2


def basis(a, m):
    out = []
    for a0 in range(a + 1):
        for a1 in range(a + 1 - a0):
            for b0 in range(m + 1):
                for b1 in range(m + 1 - b0):
                    if a0 >= 1 and b0 >= 1:
                        continue
                    out.append(((a0, a1, a - a0 - a1), (b0, b1, m - b0 - b1)))
    return out


def all_exps(n):
    return [(e0, e1, n - e0 - e1) for e0 in range(n + 1) for e1 in range(n + 1 - e0)]


# ---------------------------------------------------------------------------------------------------------------
# modular helpers
def inv3(M, p):
    """Inverse of a 3x3 integer matrix modulo p, as a list of columns."""
    Mi = flint.nmod_mat([[int(v) % p for v in row] for row in M], p).inv()
    return [[int(Mi[r, j]) for r in range(3)] for j in range(3)]


def cross_mod(x, y, p):
    return [(x[1] * y[2] - x[2] * y[1]) % p, (x[2] * y[0] - x[0] * y[2]) % p, (x[0] * y[1] - x[1] * y[0]) % p]


def smul(A, B, p, T):
    """Truncated product of series stored along the last axis (length T); broadcasting on the other axes."""
    shape = np.broadcast_shapes(A.shape, B.shape)
    C = np.zeros(shape, dtype=np.int64)
    for i in range(T):
        Ai = A[..., i:i + 1]
        if not Ai.any():
            continue
        C[..., i:] = (C[..., i:] + (Ai * B[..., : T - i]) % p) % p
    return C


def powers(S, n, p, T):
    out = [np.zeros_like(S)]
    out[0][..., 0] = 1
    for _ in range(n):
        out.append(smul(out[-1], S, p, T))
    return out


class Chart:
    """A chart: series (in f or t) of x(s) and of w = x cross dx at the sample values of s.

    xser[i]: (nsig, T); wser[i]: (nsig, 2, T) with index 0 = first differential (df or dt), 1 = second (ds).
    kind: 'line' (cell c) or 'node' (grid line PMQ)."""

    def __init__(self, kind, key, xser, wser, T):
        self.kind, self.key, self.xser, self.wser, self.T = kind, key, xser, wser, T


def line_chart(c, sig, p):
    lc = (1, c[0], c[1])
    cand = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 2), (3, -1, 1)]
    for L0 in cand:
        for S0 in cand:
            M = [list(L0), list(lc), list(S0)]
            det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                   + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
            if det % p:
                e1, e2, e3 = inv3(M, p)
                return e1, e2, e3
    raise ValueError


def make_line_chart(c, sig, p, T):
    e1, e2, e3 = line_chart(c, sig, p)
    nsig = len(sig)
    xser, wser = [], []
    c12, c13, c32, c23 = cross_mod(e1, e2, p), cross_mod(e1, e3, p), cross_mod(e3, e2, p), cross_mod(e2, e3, p)
    for r in range(3):
        a = np.zeros((nsig, T), dtype=np.int64)
        a[:, 0] = (e1[r] + sig * e3[r]) % p
        if T > 1:
            a[:, 1] = e2[r] % p
        xser.append(a)
        w = np.zeros((nsig, 2, T), dtype=np.int64)
        w[:, 0, 0] = (c12[r] + sig * c32[r]) % p
        w[:, 1, 0] = c13[r] % p
        if T > 1:
            w[:, 1, 1] = c23[r] % p
        wser.append(w)
    return Chart("line", c, xser, wser, T)


def make_node_chart(PMQ, A, sig, p, T):
    P, M, Q = PMQ
    c0 = next(c for c in sorted(A) if c not in PMQ)
    Mx = [[1, c0[0], c0[1]], [1, P[0], P[1]], [1, Q[0], Q[1]]]
    e1, e2, e3 = inv3(Mx, p)
    nsig = len(sig)
    ys = [(e2[r] + (sig * sig) % p * e3[r]) % p for r in range(3)]
    e1y = [(e1[1] * ys[2] - e1[2] * ys[1]) % p, (e1[2] * ys[0] - e1[0] * ys[2]) % p, (e1[0] * ys[1] - e1[1] * ys[0]) % p]
    e13 = cross_mod(e1, e3, p)
    ye3 = [(ys[1] * e3[2] - ys[2] * e3[1]) % p, (ys[2] * e3[0] - ys[0] * e3[2]) % p, (ys[0] * e3[1] - ys[1] * e3[0]) % p]
    xser, wser = [], []
    for r in range(3):
        a = np.zeros((nsig, T), dtype=np.int64)
        a[:, 0] = e1[r] % p
        if T > 2:
            a[:, 2] = ys[r]
        xser.append(a)
        w = np.zeros((nsig, 2, T), dtype=np.int64)
        if T > 1:
            w[:, 0, 1] = (2 * e1y[r]) % p
        if T > 2:
            w[:, 1, 2] = (2 * sig * e13[r]) % p
        if T > 4:
            w[:, 1, 4] = (2 * sig * ye3[r]) % p
        wser.append(w)
    return Chart("node", PMQ, xser, wser, T)


def chart_coefficients(chart, a, m, mons, p):
    """Array C[mon, sig, k, t]: coefficient of t^t (or f^t) in N_k, N_k the coefficient of (d1)^(m-k) (d2)^k,
    for each basis monomial."""
    T = chart.T
    nsig = chart.xser[0].shape[0]
    mu = np.arange(1, m + 2, dtype=np.int64)
    nmu = m + 1
    X = [xs[:, None, :] * np.ones((1, nmu, 1), dtype=np.int64) for xs in chart.xser]
    W = [(ws[:, 0, None, :] + (mu[None, :, None] * ws[:, 1, None, :]) % p) % p for ws in chart.wser]
    Xp = [powers(Xi, a, p, T) for Xi in X]
    Wp = [powers(Wi, m, p, T) for Wi in W]
    alphas = all_exps(a)
    betas = all_exps(m)
    XA = np.stack([smul(smul(Xp[0][al[0]], Xp[1][al[1]], p, T), Xp[2][al[2]], p, T) for al in alphas])
    WB = np.stack([smul(smul(Wp[0][be[0]], Wp[1][be[1]], p, T), Wp[2][be[2]], p, T) for be in betas])
    ia = {al: i for i, al in enumerate(alphas)}
    ib = {be: i for i, be in enumerate(betas)}
    # values at mu_j for every basis monomial: (nmon, nsig, nmu, T)
    XAm = XA[[ia[al] for al, _ in mons]]
    WBm = WB[[ib[be] for _, be in mons]]
    vals = smul(XAm, WBm, p, T)
    # inverse Vandermonde in mu: value(mu_j) = sum_k c_k mu_j^k
    V = [[pow(int(mj), k, p) for k in range(nmu)] for mj in mu]
    Vi = flint.nmod_mat(V, p).inv()
    Vinv = np.array([[int(Vi[i, j]) for j in range(nmu)] for i in range(nmu)], dtype=np.int64)
    C = np.zeros((len(mons), nsig, nmu, T), dtype=np.int64)
    for k in range(nmu):
        acc = np.zeros((len(mons), nsig, T), dtype=np.int64)
        for j in range(nmu):
            acc = (acc + (int(Vinv[k, j]) * vals[:, :, j, :]) % p) % p
        C[:, :, k, :] = acc
    return C


def bounds(chart, A, T, m, logD=()):
    """Required orders for each coefficient index k (power of the second differential)."""
    P = pole_orders(A, T, m, logD)
    if chart.kind == "line":
        c = chart.key
        out = []
        for k in range(m + 1):
            j = m - k  # power of df
            if c in logD:  # unramified line, logarithmic pole: coefficient of df^j may have a pole of order <= j
                out.append(max(0, P[c] - j))
            else:
                out.append(max(0, P[c] - ((j + 1) // 2 if c in T else j // 2)))
        return out
    Pc, Mc, Qc = chart.key
    e = P[Pc] + P[Mc] + P[Qc]
    need = 2 * e - len(set(T) & {Pc, Mc, Qc})
    return [max(0, need)] * (m + 1)


def rows_from(C, bnd, sig_idx=None):
    blocks = []
    for k, b in enumerate(bnd):
        for t in range(b):
            blk = C[:, :, k, t] if sig_idx is None else C[:, sig_idx, k, t]
            blocks.append(blk.T)
    if not blocks:
        return np.zeros((0, C.shape[0]), dtype=np.int64)
    return np.concatenate(blocks, axis=0)


def nullspace_mod(M, p, ncols):
    """Basis (as columns, ncols x d numpy array) of the kernel of M modulo p."""
    if M.shape[0] == 0:
        return np.eye(ncols, dtype=np.int64)
    Mf = flint.nmod_mat(M.shape[0], M.shape[1], [int(v) for v in M.flatten()], p)
    X, nullity = Mf.nullspace()
    if nullity == 0:
        return np.zeros((ncols, 0), dtype=np.int64)
    return np.array([[int(X[i, j]) for j in range(nullity)] for i in range(ncols)], dtype=np.int64)


def matmul_mod(A, B, p):
    """(A @ B) mod p for int64 arrays with entries < p < 2^28, chunked to avoid overflow."""
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    step = 64
    for s in range(0, A.shape[1], step):
        out = (out + (A[:, s:s + step] @ B[s:s + step, :]) % p) % p
    return out


class Problem:
    """All chart coefficient arrays for (A, m, a); reused for every character with that a.

    Line charts are sampled at a + m + 1 values of s and node charts at 2a + 3m + 1 values: more than the degree in s
    of every condition, so the sampled conditions are equivalent to the polynomial identities."""

    def __init__(self, A, m, a, p, logD=()):
        self.A, self.m, self.a, self.p = A, m, a, p
        self.mons = basis(a, m)
        h = (m + 1) // 2
        sigL = (np.arange(2, 2 + a + m + 1, dtype=np.int64) * 7919 + 13) % p
        sigN = (np.arange(2, 2 + 2 * a + 3 * m + 1, dtype=np.int64) * 7919 + 13) % p
        self.charts = []
        for c in sorted(A):
            self.charts.append(make_line_chart(c, sigL, p, T=max(1, h)))
        for c in sorted(logD):
            self.charts.append(make_line_chart(c, sigL, p, T=max(1, m)))
        for PMQ in grid_lines():
            if all(c in A for c in PMQ):
                self.charts.append(make_node_chart(PMQ, A, sigN, p, T=max(1, 6 * h)))
        self.coeffs = [chart_coefficients(ch, a, m, self.mons, p) for ch in self.charts]


def solve(prob, A, T, m, p, first=6, logD=()):
    """Upper bounds modulo p: (dim after the line conditions, dim regular on the resolution, kernel basis).

    The line conditions are imposed in full.  The node conditions are first imposed at `first` sample values only
    (a subset of the conditions, so still an upper bound); if that bound is not 0, at all sample values."""
    n = len(prob.mons)
    line_rows = [rows_from(C, bounds(ch, A, T, m, logD)) for ch, C in zip(prob.charts, prob.coeffs) if ch.kind == "line"]
    Ml = np.concatenate(line_rows, axis=0) if line_rows else np.zeros((0, n), dtype=np.int64)
    K = nullspace_mod(Ml, p, n)
    d_lines = K.shape[1]
    nodes = [(ch, C) for ch, C in zip(prob.charts, prob.coeffs) if ch.kind == "node"]
    if d_lines == 0 or not nodes:
        return d_lines, d_lines, K
    nsigN = nodes[0][1].shape[1]
    for idx in (np.arange(min(first, nsigN)), None):
        Mn = np.concatenate([rows_from(C, bounds(ch, A, T, m, logD), idx) for ch, C in nodes], axis=0)
        R = matmul_mod(Mn, K, p)
        K2 = nullspace_mod(R, p, d_lines)
        if K2.shape[1] == 0:
            return d_lines, 0, np.zeros((n, 0), dtype=np.int64)
    return d_lines, K2.shape[1], matmul_mod(K, K2, p)
