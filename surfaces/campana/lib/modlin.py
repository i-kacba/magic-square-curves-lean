"""Dense linear algebra over F_p with numpy float64 (exact while p < 2**19.5).

Only two entry points are used elsewhere:

    rank_mod(M, p)        -> rank of M over F_p
    nullspace_mod(M, p)   -> (N, pivot_cols) with N of shape (ncols, nullity), M N = 0 mod p,
                             columns of N a basis of the right kernel

The elimination is a right-looking blocked LU with row pivoting; all products are
float64 matrix products of integers < p, reduced mod p before any partial sum can
reach 2**53 (inner dimensions are chunked).  A rank found modulo p is a lower bound
for the rank over Q, hence nullity mod p is an UPPER bound for the nullity over Q,
and nullity 0 mod p proves nullity 0 over Q.
"""
import numpy as np

P_DEFAULT = 524287          # 2**19 - 1, prime
P_SECOND = 524269           # another prime below 2**19


def _mm(A, B, p):
    """(A @ B) mod p, exact, for float64 arrays with entries in [0, p)."""
    k = A.shape[1]
    lim = max(1, int((2 ** 53 - 1) // (p * p)) - 1)
    if k <= lim:
        return np.mod(A @ B, p)
    out = np.zeros((A.shape[0], B.shape[1]))
    for s in range(0, k, lim):
        out += np.mod(A[:, s:s + lim] @ B[s:s + lim, :], p)
        np.mod(out, p, out=out)
    return out


def _echelon(M, p, block=64):
    """Row echelon form (not reduced). Returns (A, pivot_cols); pivot rows are 0..rank-1."""
    A = np.mod(np.asarray(M, dtype=np.float64), p)
    r, n = A.shape
    piv = []
    r0 = 0
    c0 = 0
    while c0 < n and r0 < r:
        c1 = min(n, c0 + block)
        b = c1 - c0
        rr = r - r0
        panel = A[r0:, c0:c1].copy()
        L = np.zeros((rr, b))
        k = 0
        for j in range(b):
            if k >= rr:
                break
            nz = np.flatnonzero(panel[k:, j])
            if nz.size == 0:
                continue
            q = k + int(nz[0])
            if q != k:
                panel[[k, q]] = panel[[q, k]]
                L[[k, q]] = L[[q, k]]
                A[[r0 + k, r0 + q]] = A[[r0 + q, r0 + k]]
            inv = pow(int(panel[k, j]), -1, p)
            mult = np.mod(panel[k + 1:, j] * inv, p)
            L[k + 1:, k] = mult
            if mult.size:
                panel[k + 1:, j:] = np.mod(panel[k + 1:, j:] - np.outer(mult, panel[k, j:]), p)
            piv.append(c0 + j)
            k += 1
        A[r0:, c0:c1] = panel
        if k and c1 < n:
            T = A[r0:, c1:]
            for i in range(1, k):
                T[i] = np.mod(T[i] - np.mod(L[i, :i] @ T[:i], p), p)
            if rr > k:
                T[k:] = np.mod(T[k:] - _mm(L[k:, :k], T[:k], p), p)
        r0 += k
        c0 = c1
    return A, piv


def rank_mod(M, p=P_DEFAULT):
    if M.shape[0] == 0 or M.shape[1] == 0:
        return 0
    return len(_echelon(M, p)[1])


def nullspace_mod(M, p=P_DEFAULT, block=64):
    r, n = M.shape
    if r == 0:
        return np.eye(n), []
    A, piv = _echelon(M, p)
    rk = len(piv)
    free = [j for j in range(n) if j not in set(piv)]
    nf = len(free)
    N = np.zeros((n, nf))
    if nf == 0:
        return N, piv
    N[free, np.arange(nf)] = 1.0
    if rk == 0:
        return N, piv
    U = A[:rk][:, piv]            # upper triangular, non-zero diagonal
    F = A[:rk][:, free]
    X = np.zeros((rk, nf))
    for hi in range(rk, 0, -block):
        lo = max(0, hi - block)
        rhs = F[lo:hi].copy()
        if hi < rk:
            rhs = np.mod(rhs - _mm(U[lo:hi, hi:], X[hi:], p), p)
        for i in range(hi - 1, lo - 1, -1):
            row = rhs[i - lo]
            if i + 1 < hi:
                row = np.mod(row - np.mod(U[i, i + 1:hi] @ X[i + 1:hi], p), p)
            X[i] = np.mod(row * pow(int(U[i, i]), -1, p), p)
    N[piv, :] = np.mod(-X, p)
    return N, piv


def matmul_mod(A, B, p=P_DEFAULT):
    return _mm(np.asarray(A, dtype=np.float64), np.asarray(B, dtype=np.float64), p)


if __name__ == "__main__":      # self-test against a brute-force elimination
    rng = np.random.default_rng(1)
    for (r, n, rk) in [(7, 5, 3), (40, 60, 25), (300, 220, 150), (500, 700, 500), (130, 130, 0)]:
        p = P_DEFAULT
        Lm = rng.integers(0, p, size=(r, rk)).astype(np.float64)
        Rm = rng.integers(0, p, size=(rk, n)).astype(np.float64)
        M = _mm(Lm, Rm, p) if rk else np.zeros((r, n))
        N, piv = nullspace_mod(M, p)
        assert rank_mod(M, p) == rk == len(piv), (r, n, rk, rank_mod(M, p))
        assert N.shape == (n, n - rk)
        assert not np.any(_mm(M, N, p)) if N.shape[1] else True
        assert rank_mod(N.T.copy(), p) == n - rk
    print("modlin self-test ok")
