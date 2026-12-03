"""Memory-lean version of symdiff.py for higher degrees m (same conditions, same proofs; see symdiff.py and REPORT.md
Lemma 1 and Lemma 3).

Differences: chart coefficients are computed in chunks of monomials; line-chart arrays are stored as int32;
node conditions are never stored for all monomials, only evaluated on the kernel of the line conditions; the line
conditions are first imposed at a subset of the sample values (an upper bound, exact when it gives 0) and at all
sample values only when that bound is non-zero.
"""
import numpy as np
import flint

from symdiff import (basis, all_exps, powers, smul, make_line_chart, make_node_chart, grid_lines, pole_orders,
                     bounds, nullspace_mod, matmul_mod)


def _vinv(m, p):
    nmu = m + 1
    mu = np.arange(1, m + 2, dtype=np.int64)
    V = [[pow(int(mj), k, p) for k in range(nmu)] for mj in mu]
    Vi = flint.nmod_mat(V, p).inv()
    return mu, np.array([[int(Vi[i, j]) for j in range(nmu)] for i in range(nmu)], dtype=np.int64)


class ChartEval:
    """Precomputed powers for one chart; evaluates C[mon, sig, k, t] for chunks of monomials."""

    def __init__(self, chart, a, m, p):
        self.chart, self.a, self.m, self.p = chart, a, m, p
        T = chart.T
        mu, self.Vinv = _vinv(m, p)
        nmu = m + 1
        X = [xs[:, None, :] * np.ones((1, nmu, 1), dtype=np.int64) for xs in chart.xser]
        W = [(ws[:, 0, None, :] + (mu[None, :, None] * ws[:, 1, None, :]) % p) % p for ws in chart.wser]
        Xp = [powers(Xi, a, p, T) for Xi in X]
        Wp = [powers(Wi, m, p, T) for Wi in W]
        self.alphas = all_exps(a)
        self.betas = all_exps(m)
        self.XA = np.stack([smul(smul(Xp[0][al[0]], Xp[1][al[1]], p, T), Xp[2][al[2]], p, T) for al in self.alphas])
        self.WB = np.stack([smul(smul(Wp[0][be[0]], Wp[1][be[1]], p, T), Wp[2][be[2]], p, T) for be in self.betas])
        self.ia = {al: i for i, al in enumerate(self.alphas)}
        self.ib = {be: i for i, be in enumerate(self.betas)}

    def coeffs(self, mons):
        p, T = self.p, self.chart.T
        vals = smul(self.XA[[self.ia[al] for al, _ in mons]], self.WB[[self.ib[be] for _, be in mons]], p, T)
        # vals: (n, nsig, nmu, T) -> C: (n, nsig, k, T) with C_k = sum_j Vinv[k, j] vals_j
        C = np.tensordot(vals, self.Vinv.T, axes=([2], [0])) % p  # (n, nsig, T, k)
        return np.ascontiguousarray(np.transpose(C, (0, 1, 3, 2)))


def rows_sig(C, bnd, sig_idx):
    blocks = []
    for k, b_ in enumerate(bnd):
        for t in range(b_):
            blocks.append(C[:, sig_idx, k, t].T)
    if not blocks:
        return np.zeros((0, C.shape[0]), dtype=np.int64)
    return np.concatenate(blocks, axis=0).astype(np.int64)


class BigProblem:
    def __init__(self, A, m, a, p, chunk=400):
        self.A, self.m, self.a, self.p, self.chunk = A, m, a, p, chunk
        self.mons = basis(a, m)
        h = (m + 1) // 2
        self.sigL = (np.arange(2, 2 + a + m + 1, dtype=np.int64) * 7919 + 13) % p
        self.sigN = (np.arange(2, 2 + 2 * a + 3 * m + 1, dtype=np.int64) * 7919 + 13) % p
        self.lines = []
        for c in sorted(A):
            ch = make_line_chart(c, self.sigL, p, T=max(1, h))
            ev = ChartEval(ch, a, m, p)
            parts = [ev.coeffs(self.mons[s:s + chunk]).astype(np.int32) for s in range(0, len(self.mons), chunk)]
            self.lines.append((ch, np.concatenate(parts, axis=0)))
        self.node_charts = [make_node_chart(PMQ, A, self.sigN, p, T=max(1, 6 * h))
                            for PMQ in grid_lines() if all(c in A for c in PMQ)]
        self._node_evals = None

    def node_evals(self):
        if self._node_evals is None:
            self._node_evals = [ChartEval(ch, self.a, self.m, self.p) for ch in self.node_charts]
        return self._node_evals

    def node_values_on(self, K):
        """For a kernel basis K (n x d), the node-chart coefficients of the d forms: list of (chart, (d, nsig, k, T))."""
        out = []
        p = self.p
        for ev in self.node_evals():
            acc = None
            for s in range(0, len(self.mons), self.chunk):
                C = ev.coeffs(self.mons[s:s + self.chunk])  # (c, nsig, k, T)
                Kc = K[s:s + self.chunk, :]  # (c, d)
                part = np.zeros((K.shape[1],) + C.shape[1:], dtype=np.int64)
                for j in range(0, C.shape[0], 32):
                    part = (part + np.tensordot(Kc[j:j + 32, :].T, C[j:j + 32], axes=([1], [0])) % p) % p
                acc = part if acc is None else (acc + part) % p
            out.append((ev.chart, acc))
        return out


def solve_big(prob, T, m, nsub=10):
    A, p = prob.A, prob.p
    n = len(prob.mons)
    nsigL = len(prob.sigL)
    K = None
    for idx in (np.arange(min(nsub, nsigL)), np.arange(nsigL)):
        Ml = np.concatenate([rows_sig(C, bounds(ch, A, T, m), idx) for ch, C in prob.lines], axis=0)
        K = nullspace_mod(Ml, p, n)
        if K.shape[1] == 0:
            return 0, 0, K
        if len(idx) == nsigL:
            break
    d_lines = K.shape[1]
    if not prob.node_charts:
        return d_lines, d_lines, K
    vals = prob.node_values_on(K)
    blocks = []
    for ch, V in vals:  # V: (d, nsig, k, T)
        bnd = bounds(ch, A, T, m)
        for k, b_ in enumerate(bnd):
            for t in range(b_):
                blocks.append(V[:, :, k, t].T)  # (nsig, d)
    R = np.concatenate(blocks, axis=0) if blocks else np.zeros((0, d_lines), dtype=np.int64)
    K2 = nullspace_mod(R, p, d_lines)
    if K2.shape[1] == 0:
        return d_lines, 0, np.zeros((n, 0), dtype=np.int64)
    return d_lines, K2.shape[1], matmul_mod(K, K2, p)
