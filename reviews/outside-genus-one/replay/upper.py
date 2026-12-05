"""Replay of Theorem G1E: upper bound deg gcd(R_01^h, R_02^h) modulo p on one specialised line (Lemma S).

R_0j(x) = Res_u^(71,71)(M_0, M_j), formal degree 2*71*233 = 33086.  Computed by evaluation at the 2^16-th roots of
unity mod an NTT prime (own numpy NTT), univariate resultants at each point, inverse NTT.  Checks: the
interpolated polynomial has no coefficient above 33086; direct evaluations at random points agree; a sample of
the pointwise resultants is recomputed by a Sylvester determinant (own Gaussian elimination mod p)."""
import random

import flint
import numpy as np

from minors import DEGU, DEGX

NFORM = 2 * DEGU * DEGX   # 33086
LOGN = 16
NPTS = 1 << LOGN           # 65536 > 33086
PRIMES = {2013265921: 31, 469762049: 3, 998244353: 3}   # NTT primes and a primitive root


def root_of_unity(p):
    g = PRIMES[p]
    assert (p - 1) % NPTS == 0
    w = pow(g, (p - 1) // NPTS, p)
    assert pow(w, NPTS // 2, p) == p - 1
    return w


def _bitrev(n):
    r = np.zeros(n, dtype=np.int64)
    bits = n.bit_length() - 1
    for i in range(n):
        r[i] = int(format(i, '0%db' % bits)[::-1], 2)
    return r


_REV = None


def ntt(a, root, p):
    """a: (B, n) int64 array, n = NPTS.  Returns A[:, k] = sum_j a[:, j] root^(j k) mod p."""
    global _REV
    if _REV is None:
        _REV = _bitrev(NPTS)
    B, n = a.shape
    a = a[:, _REV] % p
    length = 2
    while length <= n:
        wl = pow(root, n // length, p)
        half = length // 2
        tw = np.empty(half, dtype=np.int64)
        cur = 1
        for k in range(half):
            tw[k] = cur
            cur = cur * wl % p
        a = a.reshape(B, n // length, length)
        u = a[:, :, :half]
        v = (a[:, :, half:] * tw) % p
        a = np.concatenate(((u + v) % p, (u - v) % p), axis=2).reshape(B, n)
        length *= 2
    return a


def intt(A, root, p):
    a = ntt(A, pow(root, -1, p), p)
    return (a * pow(NPTS, -1, p)) % p


def sylvester_res(F, G, n, p):
    """Res_{n,n}(F, G) mod p by Gaussian elimination of the 2n x 2n Sylvester matrix (F, G coefficient lists,
    low to high, length n + 1)."""
    N = 2 * n
    M = [[0] * N for _ in range(N)]
    for r in range(n):          # n rows of F (deg n), shifted
        for i in range(n + 1):
            M[r][r + i] = F[n - i] % p
    for r in range(n):
        for i in range(n + 1):
            M[n + r][r + i] = G[n - i] % p
    det = 1
    for c in range(N):
        piv = next((r for r in range(c, N) if M[r][c]), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det = det * M[c][c] % p
        inv = pow(M[c][c], -1, p)
        for r in range(c + 1, N):
            if M[r][c]:
                f = M[r][c] * inv % p
                Mr, Mc = M[r], M[c]
                for k in range(c, N):
                    Mr[k] = (Mr[k] - f * Mc[k]) % p
    return det % p


def res_formal(Fl, Gl, p):
    """Res_{71,71} for coefficient lists (low to high) of length DEGU + 1."""
    F = flint.nmod_poly(Fl, p)
    G = flint.nmod_poly(Gl, p)
    if F.degree() == DEGU and G.degree() == DEGU:
        return int(F.resultant(G))
    return sylvester_res(Fl, Gl, DEGU, p)


def coeff_matrix(UC, p):
    """ucoeffs (list over u-power of lists over x-power) -> (DEGU+1, NPTS) int64 mod p, zero padded."""
    C = np.zeros((DEGU + 1, NPTS), dtype=np.int64)
    for i, row in enumerate(UC):
        C[i, :len(row)] = [v % p for v in row]
    return C


def eval_direct(UC, x0, p):
    return [sum(v * pow(x0, a, p) for a, v in enumerate(row)) % p for row in UC]


def resultants_modp(UCs, p, pairs=((0, 1), (0, 2)), nsyl=12, seed=1):
    w = root_of_unity(p)
    V = [ntt(coeff_matrix(uc, p), w, p) for uc in UCs]     # V[j][i, k] = coeff of u^i of M_j(w^k, u)
    vals = {pr: np.zeros((1, NPTS), dtype=np.int64) for pr in pairs}
    nsyl_used = 0
    for k in range(NPTS):
        cols = [V[j][:, k].tolist() for j in range(len(UCs))]
        for (i, j) in pairs:
            vals[(i, j)][0, k] = res_formal(cols[i], cols[j], p)
    # Sylvester cross-check of a random sample of the pointwise resultants
    R = random.Random(seed)
    for _ in range(nsyl):
        k = R.randrange(NPTS)
        cols = [V[j][:, k].tolist() for j in range(len(UCs))]
        for (i, j) in pairs:
            assert sylvester_res(cols[i], cols[j], DEGU, p) == vals[(i, j)][0, k], 'Sylvester mismatch'
        nsyl_used += 1
    out = {}
    for pr in pairs:
        co = intt(vals[pr], w, p)[0]
        assert not co[NFORM + 1:].any(), 'interpolated resultant has degree > 33086'
        out[pr] = flint.nmod_poly([int(v) for v in co[:NFORM + 1]], p)
    # direct check at random points off the evaluation set
    for _ in range(2):
        x0 = R.randrange(2, p)
        cols = [eval_direct(uc, x0, p) for uc in UCs]
        for (i, j) in pairs:
            assert res_formal(cols[i], cols[j], p) == int(out[(i, j)](x0)), 'direct evaluation mismatch'
    return out, nsyl_used


def order_at(P, s, p):
    lin = flint.nmod_poly([(-s) % p, 1], p)
    k = 0
    while not P.is_zero():
        q, r = divmod(P, lin)
        if not r.is_zero():
            break
        P = q
        k += 1
    return k


def gcd_report(Rs, special_modp, p):
    """Rs: dict pair -> nmod_poly.  special_modp: list of (name, s mod p).  Returns the bookkeeping."""
    R1, R2 = Rs[(0, 1)], Rs[(0, 2)]
    assert not R1.is_zero() and not R2.is_zero()
    G = R1.gcd(R2)
    d1, d2 = NFORM - R1.degree(), NFORM - R2.degree()
    rep = {'deg_R01': R1.degree(), 'deg_R02': R2.degree(), 'deg_gcd_affine': G.degree(),
           'z_power': min(d1, d2), 'D_p': G.degree() + min(d1, d2), 'points': {}}
    tot = 0
    for name, s in special_modp:
        o1, o2, og = order_at(R1, s, p), order_at(R2, s, p), order_at(G, s, p)
        rep['points'][name] = (o1, o2, og)
        tot += og
    rep['points']['infinity'] = (d1, d2, min(d1, d2))
    rep['special_affine_total'] = tot
    rep['nonspecial_degree'] = G.degree() - tot
    return rep
