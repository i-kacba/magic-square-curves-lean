"""Binary forms of plane symmetric tensors and the rank-one (perfect power) test.

A plane tensor P(x; w), bihomogeneous of bidegree (a, m), w = x cross dx, is evaluated in the
chart x0 = 1, x = (1, a, b), dx = (0, da, db):  w = da*(-b, 0, 1) + db*(a, -1, 0).  The result
is the binary form  sum_k F_k da^(m-k) db^k  in the tangent direction (da, db).

A binary form of degree m is a perfect m-th power of a linear form iff the 2 x m Hankel
matrix of its normalised coefficients alpha_k = F_k / binom(m, k) has rank <= 1, i.e. iff
all minors  alpha_k alpha_(l+1) - alpha_(k+1) alpha_l  (0 <= k < l <= m-1) vanish.
(Only the direction "perfect power => minors vanish" is used for the no-go proofs; it holds
over every ring.)
"""
from math import comb

import numpy as np

from modlin import matmul_mod


def binform_table(pr, a_val, b_val, p):
    """Matrix M (N0 x (m+1)) mod p: row j = binary form of the j-th standard monomial of pr
    at the point (1, a_val, b_val)."""
    m = pr.m
    xv = (1, a_val % p, b_val % p)
    xA = np.array([pow(xv[0], A[0], p) * pow(xv[1], A[1], p) % p * pow(xv[2], A[2], p) % p
                   for A in pr.xs], dtype=np.int64)
    u = (-b_val % p, 0, 1)           # coefficient of da
    v = (a_val % p, p - 1, 0)        # coefficient of db
    lin = [np.array([u[i], v[i]], dtype=np.int64) for i in range(3)]
    # powers of the three linear forms
    pw = []
    for i in range(3):
        row = [np.array([1], dtype=np.int64)]
        for _ in range(m):
            row.append(np.convolve(row[-1], lin[i]) % p)
        pw.append(row)
    WB = np.zeros((len(pr.ws), m + 1), dtype=np.int64)
    for t, B in enumerate(pr.ws):
        f = np.convolve(np.convolve(pw[0][B[0]], pw[1][B[1]]) % p, pw[2][B[2]]) % p
        WB[t, :len(f)] = f
    M = (xA[pr.ia][:, None] * WB[pr.ib]) % p
    return M


def forms_at(pr, K, a_val, b_val, p):
    """Binary forms (d x (m+1)) of the kernel basis K (N0 x d) at (1, a, b)."""
    M = binform_table(pr, a_val, b_val, p).astype(np.float64)
    return np.rint(matmul_mod(K.T, M, p)).astype(np.int64)


def normalise(F, m, p):
    inv = np.array([pow(comb(m, k), -1, p) for k in range(m + 1)], dtype=np.int64)
    return (F * inv[None, :]) % p


def minor_pairs(m):
    return [(k, l) for k in range(m) for l in range(k + 1, m)]


def polar_minors(Al, Bl, m, p):
    """Polarised Hankel minors of two batches of normalised coefficient vectors.
    Al, Bl: arrays (n x (m+1)).  Returns (n x #minors):
      Al_k Bl_(l+1) + Bl_k Al_(l+1) - Al_(k+1) Bl_l - Bl_(k+1) Al_l   (twice the polar form)."""
    cols = []
    for k, l in minor_pairs(m):
        c = (Al[:, k] * Bl[:, l + 1] + Bl[:, k] * Al[:, l + 1]
             - Al[:, k + 1] * Bl[:, l] - Bl[:, k + 1] * Al[:, l]) % p
        cols.append(c)
    return np.stack(cols, axis=1) % p


def minors(Al, m, p):
    cols = []
    for k, l in minor_pairs(m):
        cols.append((Al[:, k] * Al[:, l + 1] - Al[:, k + 1] * Al[:, l]) % p)
    return np.stack(cols, axis=1) % p
