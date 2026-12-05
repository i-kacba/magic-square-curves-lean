"""Controls for rankone.py.

usage:  python3 validate.py

A. Positive control (a rank-one form exists and mixes two characters).  theta_g = z_g (X_g.w)/l_g
   (g a grid line, X_g its triple point, z_g = prod_{c in g} z_c, l_g = prod_{c in g} l_c) is a
   section of Omega(h).  In S^2 Omega(2h) the form (theta_g + theta_g')^2 is a pure square with
   components in the characters {} and g xor g'.  Checks:
   A1  the explicit numerators of theta_g^2, theta_g theta_g', theta_g'^2 lie in the kernels computed
       by the engine (conventions of the standard monomials and of the binary forms agree);
   A2  evaluated at actual points of V over F_p (all 256 sign patterns of the square roots), the
       minors of (theta_g + theta_g')^2 vanish and those of theta_g^2 + theta_g'^2 do not;
   A3  steps 1-2 of rankone.py, run on L = L_{} + L_{g xor g'}, must NOT certify "no rank-one".
B. Carlson's omega_4 (m = 4, regular on W) and omega_3: their minors are non-zero at a point
   (genuine 4-web, 3-web).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
sys.path.insert(0, HERE)
from symdiff import Problem, CELLS, GRID_LINES, triple_point, modular_kernel  # noqa: E402
from modlin import rank_mod  # noqa: E402
from binforms import forms_at, normalise, minors, minor_pairs  # noqa: E402
from rankone import blocks, block_matrix, sample_forms  # noqa: E402

p = 524287
rng = np.random.default_rng(5)


def ell(c, a, b):
    return (1 + c[0] * a + c[1] * b) % p


def linform(X, a, b):
    """X . w as a binary form (coefficients of da, db) at (1, a, b)."""
    u = (-b % p, 0, 1)
    v = (a % p, p - 1, 0)
    return np.array([sum(X[i] * u[i] for i in range(3)) % p, sum(X[i] * v[i] for i in range(3)) % p], dtype=np.int64)


def explicit_form(scalar_fn, lin_list, a, b, m):
    """Binary form of scalar(x) * prod (X_k . w) at (1, a, b), coefficients of da^(m-k) db^k."""
    f = np.array([1], dtype=np.int64)
    for X in lin_list:
        f = np.convolve(f, linform(X, a, b)) % p
    assert len(f) == m + 1
    return (f * scalar_fn(a, b)) % p


def space(m, n, T):
    pr = Problem(m, n, T, p=p)
    r = pr.solve(lines_only=True, keep_kernel=True)
    return pr, r["kernel"]


def coords_in(pr, K, fn, m, npts=60):
    """Solve sum_i c_i F_i = G (binary forms at npts points); return c or None."""
    A, y = [], []
    for _ in range(npts):
        a, b = (int(v) for v in rng.integers(2, p - 1, size=2))
        F = forms_at(pr, K, a, b, p)          # d x (m+1)
        A.append(F.T)
        y.append(fn(a, b))
    A = np.concatenate(A, axis=0) % p
    y = np.concatenate(y) % p
    r1 = rank_mod(A.astype(np.float64), p)
    r2 = rank_mod(np.concatenate([A, y[:, None]], axis=1).astype(np.float64), p)
    if r2 > r1:
        return None
    # least-squares mod p: solve by Gaussian elimination on [A | y]
    M = np.concatenate([A, y[:, None]], axis=1) % p
    nrow, ncol = M.shape
    M = M.copy()
    piv, row = [], 0
    for col in range(ncol - 1):
        nz = np.flatnonzero(M[row:, col])
        if nz.size == 0:
            continue
        q = row + int(nz[0])
        M[[row, q]] = M[[q, row]]
        M[row] = (M[row] * pow(int(M[row, col]), -1, p)) % p
        others = np.flatnonzero(M[:, col])
        others = others[others != row]
        M[others] = (M[others] - np.outer(M[others, col], M[row])) % p
        piv.append(col)
        row += 1
        if row == nrow:
            break
    c = np.zeros(ncol - 1, dtype=np.int64)
    for k, col in enumerate(piv):
        c[col] = M[k, -1]
    return c


def sqrt_mod(v):
    v %= p
    r = pow(v, (p + 1) // 4, p)
    return r if r * r % p == v else None


def main():
    g = tuple((i, -1) for i in (-1, 0, 1))        # row j = -1
    gp = tuple((-1, j) for j in (-1, 0, 1))       # column i = -1
    Xg, Xgp = triple_point(g), triple_point(gp)
    T0, T1 = (), tuple(sorted(set(g) ^ set(gp)))
    m, n = 2, 2
    pr0, K0 = space(m, n, T0)
    pr1, K1 = space(m, n, T1)
    print("A: S^2 Omega(2h): dim L_{} = %d, dim L_{g xor g'} = %d" % (K0.shape[1], K1.shape[1]))

    def prod_ell(cells):
        return lambda a, b: int(np.prod([ell(c, a, b) for c in cells], dtype=object) % p)

    not_g = [c for c in CELLS if c not in g]
    not_gp = [c for c in CELLS if c not in gp]
    not_both = [c for c in CELLS if c not in g and c not in gp]
    th_gg = lambda a, b: explicit_form(prod_ell(not_g), [Xg, Xg], a, b, m)        # theta_g^2
    th_pp = lambda a, b: explicit_form(prod_ell(not_gp), [Xgp, Xgp], a, b, m)     # theta_g'^2
    th_gp = lambda a, b: explicit_form(prod_ell(not_both), [Xg, Xgp], a, b, m)    # theta_g theta_g'
    c_gg = coords_in(pr0, K0, th_gg, m)
    c_pp = coords_in(pr0, K0, th_pp, m)
    c_gp = coords_in(pr1, K1, th_gp, m)
    print("A1 membership: theta_g^2 %s, theta_g'^2 %s, theta_g theta_g' %s"
          % (c_gg is not None, c_pp is not None, c_gp is not None))
    assert c_gg is not None and c_pp is not None and c_gp is not None

    # A2: evaluation on V.  omega = z^T P / prod l^(e), e_c = 1 for every c (m = 2): common factor.
    # z_g z_g' = z^{g xor g'} * l_{common}; theta_g theta_g' = z^{T1} * (numerator th_gp) / prod l
    cnt_ok, cnt_bad = 0, 0
    tested = 0
    while tested < 5:
        a, b = (int(v) for v in rng.integers(2, p - 1, size=2))
        roots = {c: sqrt_mod(ell(c, a, b)) for c in CELLS}
        if any(r is None for r in roots.values()):
            continue
        tested += 1
        F0 = forms_at(pr0, K0, a, b, p)
        F1 = forms_at(pr1, K1, a, b, p)
        for signs in range(256):
            eps = {c: (-1 if (signs >> k) & 1 else 1) for k, c in enumerate(CELLS[:8])}
            eps[CELLS[8]] = 1
            z = {c: eps[c] * roots[c] % p for c in CELLS}
            zT1 = int(np.prod([z[c] for c in T1], dtype=object) % p)
            P_gg = (c_gg @ F0) % p
            P_pp = (c_pp @ F0) % p
            P_gp = (zT1 * ((c_gp @ F1) % p)) % p
            rank1 = (P_gg + 2 * P_gp + P_pp) % p
            other = (P_gg + P_pp) % p
            mr = minors(normalise(rank1[None, :], m, p), m, p)
            mo = minors(normalise(other[None, :], m, p), m, p)
            cnt_ok += int(not mr.any())
            cnt_bad += int(mo.any())
    print("A2 on V: (theta_g+theta_g')^2 minors vanish at %d/%d points; theta_g^2+theta_g'^2 minors non-zero at %d/%d"
          % (cnt_ok, 5 * 256, cnt_bad, 5 * 256))
    assert cnt_ok == 5 * 256 and cnt_bad == 5 * 256

    # A3: the certificate must fail on this space
    spaces = [(T0, pr0, K0), (T1, pr1, K1)]
    by_u = blocks(spaces)
    pts, F = sample_forms(spaces, m, p, 60)
    defic = []
    for U, prs in by_u.items():
        M, _ = block_matrix(spaces, prs, pts, F, m, p)
        rk = rank_mod(M.astype(np.float64), p)
        defic.append((len(U), M.shape[1], rk))
    print("A3 blocks (|U|, columns, rank):", defic)
    step1_ok = all(rk == c for (u, c, rk) in defic if u > 0)
    step2 = []
    for i in range(2):
        M, _ = block_matrix(spaces, [(i, i)], pts, F, m, p)
        step2.append((M.shape[1], rank_mod(M.astype(np.float64), p)))
    step2_ok = all(c == rk for c, rk in step2)
    print("A3 step 1 full: %s, step 2 per character (cols, rank): %s -> certificate %s (must be False)"
          % (step1_ok, step2, step1_ok and step2_ok))
    assert not (step1_ok and step2_ok)

    # B: omega_4 (regular, trivial character) and omega_3
    pr4, K4 = modular_kernel(4, 0, (), p, mu=0)
    assert K4.shape[1] == 1
    a, b = 12345, 67890
    F4 = normalise(forms_at(pr4, K4, a, b, p), 4, p)
    print("B omega_4: regular space dim %d, minors at a point non-zero: %s" % (K4.shape[1], bool(minors(F4, 4, p).any())))
    T3 = ((-1, 0), (0, -1), (0, 1), (1, 0))
    pr3, K3 = modular_kernel(3, 0, T3, p)
    F3 = normalise(forms_at(pr3, K3, a, b, p), 3, p)
    print("B omega_3: space dim %d, minors at a point non-zero: %s" % (K3.shape[1], bool(minors(F3, 3, p).any())))
    # omega_3 closed form x0 w0^3 + x1 w1^3 + x2 w2^3 times the four cell forms of T (REPORT 7.5)
    print("validation passed")


if __name__ == "__main__":
    main()
