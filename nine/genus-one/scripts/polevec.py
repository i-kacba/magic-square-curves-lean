"""Orders along the exceptional curves, triple point by triple point (PART2.md, section 4).

usage:  sage-python polevec.py M N        (reads ../data/scan_m{M}_n{N}_p524287.json)

For degree M, twist N*h and every character orbit whose space K of sections over V minus the
nodes is non-zero, this computes the maximal ORDER VECTORS: vectors o in Z^8 (one entry per
triple point, negative = pole) such that some non-zero section has order >= o_P along the
exceptional curves over every triple point P, and no entry can be raised.  By Proposition 3.3
such a section kills the curves of genus <= 1 with  sum_P (-o_P) m_P < -N * d.

Modulo p = 524287.  Output: ../data/polevec_m{M}_n{N}.json, one record per orbit representative:
the maximal order vectors with the dimension of the space of sections reaching them, and their
type sums (p_A, p_B, p_O) = minus the sums of the orders over the triple points of each type.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from modlin import P_DEFAULT, matmul_mod, nullspace_mod  # noqa: E402
from symdiff import GRID_LINES, modular_kernel, triple_point  # noqa: E402
from lowq import TYPE  # noqa: E402

NAMES = [TYPE[triple_point(g)] for g in GRID_LINES]


def maximal_vectors(pr, K, m, p, top=2):
    d = K.shape[1]
    lo = -(m // 2)
    C = {}
    for gi, g in enumerate(GRID_LINES):
        for mu in range(lo + 1, top + 1):
            B = pr.node_block(g, mu).astype(np.float64)
            C[gi, mu] = matmul_mod(B, K, p) if B.shape[0] else np.zeros((0, d))
    leaves = []

    def rec(gi, W, orders):
        if gi == len(GRID_LINES):
            leaves.append((tuple(orders), W.shape[1]))
            return
        # options: for every dimension reached, the largest order reaching it
        options, cur, prev_dim = [], W, None
        chain = [(lo, W)]
        for mu in range(lo + 1, top + 1):
            M = matmul_mod(C[gi, mu], cur, p) if C[gi, mu].shape[0] else np.zeros((0, cur.shape[1]))
            if M.shape[0]:
                cur = matmul_mod(cur, nullspace_mod(M, p)[0], p)
            if cur.shape[1] == 0:
                break
            chain.append((mu, cur))
        best = {}
        for mu, Wm in chain:
            best[Wm.shape[1]] = (mu, Wm)          # later (larger) mu overwrites: largest order per dimension
        for dim in sorted(best):
            mu, Wm = best[dim]
            rec(gi + 1, Wm, orders + [mu])

    rec(0, np.eye(d), [])
    # keep maximal vectors
    vecs = sorted(set(leaves), reverse=True)
    out = []
    for o, dim in vecs:
        if not any(o2 != o and all(x >= y for x, y in zip(o2, o)) for o2, _ in vecs):
            out.append((o, dim))
    return out


if __name__ == "__main__":
    m, n = int(sys.argv[1]), int(sys.argv[2])
    p = P_DEFAULT
    here = os.path.dirname(os.path.abspath(__file__))
    scan = json.load(open(os.path.join(here, "..", "data", "scan_m%d_n%d_p%d.json" % (m, n, p))))
    res = []
    for r in scan:
        if r["orb"] == 0:
            continue
        T = tuple(tuple(c) for c in r["T"])
        pr, K = modular_kernel(m, n, T, p)
        assert K.shape[1] == r["orb"]
        vecs = maximal_vectors(pr, K, m, p)
        rec = {"m": m, "n": n, "T": [list(c) for c in T], "orbit_size": r["orbit_size"], "dim": r["orb"],
               "points": NAMES, "vectors": []}
        for o, dim in vecs:
            sums = {t: -sum(x for x, nm in zip(o, NAMES) if nm[0] == t) for t in "ABO"}
            rec["vectors"].append({"orders": list(o), "dim": dim, "pA": sums["A"], "pB": sums["B"], "pO": sums["O"]})
        res.append(rec)
        print("|T|=%d %s x%d dim %d:" % (len(T), list(T), r["orbit_size"], r["orb"]), flush=True)
        for v in rec["vectors"]:
            print("     orders %s (dim %d)  (pA,pB,pO)=(%d,%d,%d)" % (dict(zip(NAMES, v["orders"])), v["dim"],
                                                                 v["pA"], v["pB"], v["pO"]), flush=True)
    with open(os.path.join(here, "..", "data", "polevec_m%d_n%d.json" % (m, n)), "w") as fh:
        json.dump(res, fh, indent=0)
    print("m=%d n=%d: %d orbits done" % (m, n, len(res)))
