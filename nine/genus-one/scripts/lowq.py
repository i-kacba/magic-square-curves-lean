"""Symmetric differentials with numerators of low degree q in the point (PART2.md, section 2).

usage:  sage-python lowq.py Q M [GROUP] [NMAX]       GROUP = d4 (default) | klein | swap | flip

A form   omega = P(x; x cross dx) * prod_c z_c^(-a_c),   P of bidegree (q, m) modulo x.w,
is a section of S^m Omega(n h) over V minus the nodes, n = 2q + 4m - sum_c a_c, iff for every
cell c the coefficient of df^k ds^(m-k) of P vanishes along L_c to order >= ceil((a_c - k)/2)
(condition (L) of REPORT.md with a_c = 2 e_c - [c in T]).  q = 0: algebraic webs (curves of
degree m in the dual plane); q = 1: Legendre transforms of foliations of degree m on the dual
plane (pencils of curves among them); q >= 2: general webs with q moving points on a line.

For given (q, m) the script enumerates all weight patterns (a_c) invariant under GROUP with a
non-zero solution space and twist n <= NMAX (default 0), keeps the exact ones (no weight can be
raised without losing dimension) and prints, for one-dimensional spaces, the order along the
exceptional curves over each of the eight triple points.  Modulo p = 524287 (dimensions are
upper bounds over Q; explicit forms are reconstructed and verified by lowq_forms.py).
Output: ../data/lowq_q{Q}_m{M}_{GROUP}.json
"""
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from modlin import P_DEFAULT, matmul_mod, nullspace_mod, rank_mod  # noqa: E402
from symdiff import CELLS, GRID_LINES, Problem, triple_point  # noqa: E402

GROUPS = {
    "d4": [[(0, 0)], [(1, 0), (-1, 0), (0, 1), (0, -1)], [(1, 1), (1, -1), (-1, 1), (-1, -1)]],
    "klein": [[(0, 0)], [(1, 0), (-1, 0)], [(0, 1), (0, -1)], [(1, 1), (1, -1), (-1, 1), (-1, -1)]],
    "swap": [[(0, 0)], [(1, 0), (0, 1)], [(-1, 0), (0, -1)], [(1, 1)], [(-1, -1)], [(1, -1), (-1, 1)]],
    "flip": [[(0, 0)], [(0, 1)], [(0, -1)], [(1, 0), (-1, 0)], [(1, 1), (-1, 1)], [(1, -1), (-1, -1)]],
}
TYPE = {(0, -2, 0): "A1", (0, 0, 2): "A2", (0, -2, 2): "B1", (0, 2, 2): "B2",
        (-2, -2, 0): "O1", (2, -2, 0): "O2", (2, 0, 2): "O3", (-2, 0, 2): "O4"}


class LowQ:
    def __init__(self, q, m, p=P_DEFAULT, seed=0):
        n = 2 * (q + 2 * m - 9 * (m // 2))
        self.pr = Problem(m, n, (), p=p, seed=seed)
        assert self.pr.a == q
        self.q, self.m, self.p, self.N0 = q, m, p, self.pr.N0
        self.wanted = [(i, k) for k in range(m + 1) for i in range(q + m - k + 1)]
        self.J = {}
        for c in CELLS:
            B = self.pr.line_block(c, wanted=self.wanted)
            self.J[c] = B.astype(np.float64).reshape(-1, len(self.wanted), self.N0)
        self.cap = 2 * (q + m) + 2

    def rows(self, c, a):
        idx = [r for r, (i, k) in enumerate(self.wanted) if 2 * i < a - k]
        return self.J[c][:, idx, :].reshape(-1, self.N0)

    def restrict(self, W, c, a):
        """Basis of W intersected with {order >= a at the cell c}."""
        if a <= 0 or W.shape[1] == 0:
            return W
        B = self.rows(c, a)
        if B.shape[0] == 0:
            return W
        return matmul_mod(W, nullspace_mod(matmul_mod(B, W, self.p), self.p)[0], self.p)

    def restrict_orbit(self, W, orbit, a):
        for c in orbit:
            W = self.restrict(W, c, a)
        return W

    def e_orders(self, v, pattern):
        """Order of the one-dimensional space spanned by v along the exceptional curves over each
        triple point (pattern: dict cell -> weight)."""
        out = {}
        for g in GRID_LINES:
            ag = sum(pattern[c] for c in g)
            mu = None
            for cand in range(self.m + 2, -(self.m // 2) - 3, -1):
                kmax = ag - self.m + cand
                if kmax <= 0:
                    mu = cand
                    break
                B = self.pr.node_block(g, kmax=kmax).astype(np.float64)
                if B.shape[0] == 0 or not np.any(matmul_mod(B, v, self.p)):
                    mu = cand
                    break
            out[TYPE[triple_point(g)]] = mu
        return out

    def scan(self, group="d4", nmax=0):
        orbits = GROUPS[group]
        target = 2 * self.q + 4 * self.m - nmax
        sizes = [len(o) for o in orbits]
        found = []

        def rec(k, W, weights):
            if W.shape[1] == 0:
                return
            if k == len(orbits):
                if sum(a * s for a, s in zip(weights, sizes)) >= target:
                    found.append((tuple(weights), W))
                return
            # largest weight on this orbit with a non-zero space
            amax, Ws = 0, {0: W}
            for a in range(1, self.cap + 1):
                Wa = self.restrict_orbit(Ws[a - 1], orbits[k], a)
                if Wa.shape[1] == 0:
                    break
                Ws[a] = Wa
                amax = a
            # bound: each remaining orbit contributes at most its largest weight on W
            best_rest = 0
            for kk in range(k + 1, len(orbits)):
                Wt, top = W, 0
                for a in range(1, self.cap + 1):
                    Wt = self.restrict_orbit(Wt, orbits[kk], a)
                    if Wt.shape[1] == 0:
                        break
                    top = a
                best_rest += top * sizes[kk]
            for a in range(amax, -1, -1):
                if sum(x * s for x, s in zip(weights, sizes)) + a * sizes[k] + best_rest < target:
                    break
                rec(k + 1, Ws[a], weights + [a])

        rec(0, np.eye(self.N0), [])
        # keep exact patterns: raising the weight on any orbit lowers the dimension
        out = []
        for weights, W in found:
            exact = True
            for k, orb in enumerate(orbits):
                if self.restrict_orbit(W, orb, weights[k] + 1).shape[1] == W.shape[1]:
                    exact = False
                    break
            if not exact:
                continue
            pattern = {c: weights[k] for k, orb in enumerate(orbits) for c in orb}
            rec_ = {"q": self.q, "m": self.m, "group": group, "weights": list(weights),
                    "pattern": {"%d,%d" % c: a for c, a in pattern.items()},
                    "twist": 2 * self.q + 4 * self.m - sum(pattern.values()), "dim": int(W.shape[1])}
            if W.shape[1] == 1:
                rec_["E_orders"] = self.e_orders(W, pattern)
            out.append(rec_)
        return out


if __name__ == "__main__":
    q, m = int(sys.argv[1]), int(sys.argv[2])
    group = sys.argv[3] if len(sys.argv) > 3 else "d4"
    nmax = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    L = LowQ(q, m)
    res = L.scan(group, nmax)
    for r in res:
        print("q=%d m=%d %s weights %s twist %d dim %d %s"
              % (q, m, group, r["weights"], r["twist"], r["dim"], r.get("E_orders", "")), flush=True)
    print("q=%d m=%d group=%s unknowns=%d: %d exact pattern(s) with twist <= %d" % (q, m, group, L.N0, len(res), nmax))
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "lowq_q%d_m%d_%s.json" % (q, m, group))
    with open(path, "w") as fh:
        json.dump(res, fh, indent=0)
