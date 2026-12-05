"""Truncated power series in a transverse coordinate u (mod p) for plane tensors near a line.

x(t, u) = (1, a0 + n1 u, b0 + n2 u),  dx = (0, da, db),  w = x cross dx.
All arrays carry the u-degree on the last axis, truncated at K terms.
"""
from math import comb

import numpy as np

from modlin import matmul_mod


def sconv(A, B, p):
    """Truncated product along the last axis (broadcasting the other axes)."""
    K = A.shape[-1]
    out = np.zeros(np.broadcast_shapes(A.shape, B.shape), dtype=np.int64)
    for i in range(K):
        for j in range(K - i):
            out[..., i + j] = (out[..., i + j] + A[..., i] * B[..., j]) % p
    return out


def bconv(F, G, p):
    """Product of binary forms with series coefficients: F (r, K), G (s, K) -> (r + s - 1, K)."""
    r, K = F.shape
    s = G.shape[0]
    out = np.zeros((r + s - 1, K), dtype=np.int64)
    for i in range(r):
        out[i:i + s] = (out[i:i + s] + sconv(F[i][None, :], G, p)) % p
    return out


def binform_series(pr, a0, b0, n1, n2, K, p):
    """M (N0 x (m+1) x K): series in u of the binary forms of the standard monomials of pr."""
    m = pr.m
    one = np.zeros(K, dtype=np.int64); one[0] = 1
    av = np.zeros(K, dtype=np.int64); av[0] = a0 % p
    bv = np.zeros(K, dtype=np.int64); bv[0] = b0 % p
    if K > 1:
        av[1] = n1 % p
        bv[1] = n2 % p
    xv = [one, av, bv]
    amax = max(max(A) for A in pr.xs) if pr.xs else 0
    pw = []
    for i in range(3):
        row = [one.copy()]
        for _ in range(amax):
            row.append(sconv(row[-1], xv[i], p))
        pw.append(row)
    xA = np.array([sconv(sconv(pw[0][A[0]], pw[1][A[1]], p), pw[2][A[2]], p) for A in pr.xs], dtype=np.int64)
    # w = da*(-b, 0, 1) + db*(a, -1, 0): binary linear forms with series coefficients, shape (2, K)
    zero = np.zeros(K, dtype=np.int64)
    neg = lambda v: (-v) % p
    lin = [np.stack([neg(bv), av]), np.stack([zero, neg(one)]), np.stack([one, zero])]
    lp = []
    for i in range(3):
        row = [one[None, :].copy()]
        for _ in range(m):
            row.append(bconv(row[-1], lin[i], p))
        lp.append(row)
    WB = np.zeros((len(pr.ws), m + 1, K), dtype=np.int64)
    for t, B in enumerate(pr.ws):
        WB[t] = bconv(bconv(lp[0][B[0]], lp[1][B[1]], p), lp[2][B[2]], p)
    X = xA[pr.ia]                     # N0 x K
    Wt = WB[pr.ib]                    # N0 x (m+1) x K
    return sconv(X[:, None, :], Wt, p)


def forms_series(pr, Kmat, a0, b0, n1, n2, K, p):
    """d x (m+1) x K series of the binary forms of the kernel basis Kmat (N0 x d)."""
    M = binform_series(pr, a0, b0, n1, n2, K, p)
    N0, mp1, _ = M.shape
    R = matmul_mod(Kmat.T, M.reshape(N0, mp1 * K).astype(np.float64), p)
    return np.rint(R).astype(np.int64).reshape(-1, mp1, K)


def binom_mod(alpha_num, alpha_den, k, p):
    """binom(alpha, k) mod p for alpha = alpha_num / alpha_den."""
    a = alpha_num * pow(alpha_den, -1, p) % p
    num, den = 1, 1
    for i in range(k):
        num = num * ((a - i) % p) % p
        den = den * (i + 1) % p
    return num * pow(den, -1, p) % p


def power_series_linear(L0, L1, alpha_num, alpha_den, K, p):
    """Series of (1 + (L1/L0) u)^alpha, alpha = alpha_num/alpha_den (L0 != 0)."""
    g = L1 * pow(L0, -1, p) % p
    return np.array([binom_mod(alpha_num, alpha_den, k, p) * pow(g, k, p) % p for k in range(K)], dtype=np.int64)
