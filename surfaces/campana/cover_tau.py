"""Degree 4 (and the tau-part of degree 6) on the cover X: the twisted forms are tau times
twisted sections, and tau is generic.

usage:  python3 cover_tau.py

1. tau = z_00 P9(x; w)/prod l_c^2 (twist -h, character {centre}; nine-genus1 REPORT 7.1), recomputed
   mod p by the engine.  At random points: discriminant, catalecticant J and the invariant
   I^3/J^2 of the binary quartic tau_x; tau_x is not a 4th power; I^3/J^2 differs from the values of
   all 15 four-point subsets of the sixth roots of unity (zeta_6 lies in F_p, p = 1 mod 6).
2. For each two-line S (D4-orbit representatives): T_S^4 (twist.py, m = 4, n = 1) and
   Q_S = H^0(O(h) x L_S) (m = 0, n = 2) mod p; check dim T_S^4 = dim Q_S and that tau * Q_S lies in
   T_S^4 (membership of the binary forms of psi_tau * psi_q in the span of the T_S basis at 40 points
   of V(F_p)).  Then T_S^4 = tau * Q_S mod p.
"""
import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
sys.path.insert(0, HERE)
from symdiff import Problem, CELLS  # noqa: E402
from modlin import rank_mod  # noqa: E402
from binforms import forms_at, normalise, minors  # noqa: E402
from twist import ambient, solve_S, cells_of  # noqa: E402
from cover_eval import random_point, eval_component  # noqa: E402

p = 524287


def quartic_invariants(F):
    """F = coefficients of a binary quartic sum_k F_k x^(4-k) y^k; returns (I, J, disc-proxy)."""
    a = normalise(np.array([F], dtype=np.int64), 4, p)[0]
    a0, a1, a2, a3, a4 = (int(v) for v in a)
    I = (a0 * a4 - 4 * a1 * a3 + 3 * a2 * a2) % p
    J = (a0 * a2 * a4 + 2 * a1 * a2 * a3 - a2 ** 3 - a0 * a3 * a3 - a1 * a1 * a4) % p
    disc = (I ** 3 - 27 * J * J) % p
    return I, J, disc


def ratio(I, J):
    return None if J == 0 else I ** 3 * pow(J * J, -1, p) % p


def hexagon_ratios():
    g = next(g for g in range(2, p) if pow(g, (p - 1) // 2, p) != 1 and pow(g, (p - 1) // 3, p) != 1)
    z6 = pow(g, (p - 1) // 6, p)
    roots = [pow(z6, k, p) for k in range(6)]
    vals = set()
    for sub in itertools.combinations(roots, 4):
        # quartic with these roots in the coordinate x/y: prod (x - r y)
        f = np.array([1], dtype=object)
        for r in sub:
            f = np.convolve(f, np.array([1, -r], dtype=object)) % p
        I, J, disc = quartic_invariants([int(v) for v in f])
        vals.add(ratio(I, J))
    return vals, z6


def main():
    rng = np.random.default_rng(23)
    # tau mod p
    prt = Problem(4, -1, ((0, 0),), p=p)
    Kt = prt.solve(lines_only=True, keep_kernel=True)["kernel"]
    assert Kt.shape[1] == 1, Kt.shape
    hexv, z6 = hexagon_ratios()
    print("hexagon four-point invariants I^3/J^2:", sorted(v for v in hexv if v is not None), "(J = 0 occurs: %s)"
          % (None in hexv))
    for _ in range(5):
        a, b = (int(v) for v in rng.integers(2, p - 1, size=2))
        F = forms_at(prt, Kt, a, b, p)[0]
        I, J, disc = quartic_invariants(F)
        mn = minors(normalise(F[None, :], 4, p), 4, p)
        print("  tau at (%d,%d): disc %s, J %s, 4th power %s, I^3/J^2 in hexagon set: %s"
              % (a, b, disc != 0, J != 0, not mn.any(), ratio(I, J) in hexv))
    # T_S^4 = tau * Q_S for the two-line orbit representatives
    amb4, amb0 = ambient(4, 1, p, verbose=False), ambient(0, 2, p, verbose=False)
    tau_terms = [(sum(1 << CELLS.index(c) for c in prt.T), prt, Kt, np.eye(1, dtype=np.int64))]
    for S in ([0, 1], [0, 2], [0, 3], [0, 4], [0, 6], [1, 4], [1, 6], [6, 7]):
        dT, _ = solve_S(S, amb4, 4, 1, p)
        keptT = solve_S.kept
        dQ, _ = solve_S(S, amb0, 0, 2, p)
        keptQ = solve_S.kept

        def terms_of(kept, spaces, dim):
            terms, c0 = [], 0
            for block, offsets, Kb in kept:
                for msk in block:
                    pr, Kc = spaces[msk]
                    d = Kc.shape[1]
                    C = np.zeros((d, dim), dtype=np.int64)
                    C[:, c0:c0 + Kb.shape[1]] = Kb[offsets[msk]:offsets[msk] + d]
                    if np.any(C):
                        terms.append((msk, pr, Kc, C))
                c0 += Kb.shape[1]
            return terms
        tT, tQ = terms_of(keptT, amb4, dT), terms_of(keptQ, amb0, dQ)
        A, Bv = [], []
        for _ in range(40):
            a, b, lv, z = random_point(rng)
            FT = eval_component(tT, dT, 4, a, b, lv, z)              # dT x 5
            FQ = eval_component(tQ, dQ, 0, a, b, lv, z)[:, 0]        # dQ
            Ft = eval_component(tau_terms, 1, 4, a, b, lv, z)[0]     # 5
            A.append(FT.T)                                            # 5 x dT
            Bv.append((np.outer(Ft, FQ)) % p)                         # 5 x dQ
        A = np.concatenate(A, axis=0)
        Bv = np.concatenate(Bv, axis=0)
        rA = rank_mod(A.astype(np.float64), p)
        rB = rank_mod(Bv.astype(np.float64), p)
        rAB = rank_mod(np.concatenate([A, Bv], axis=1).astype(np.float64), p)
        print("S=%s: dim T_S^4 = %d (rank %d), dim Q_S = %d (tau*Q_S rank %d), rank of both %d -> %s"
              % (S, dT, rA, dQ, rB, rAB, "T_S^4 = tau*Q_S" if (rAB == rA == rB == dT == dQ) else "DIFFERENT"),
              flush=True)


if __name__ == "__main__":
    main()
