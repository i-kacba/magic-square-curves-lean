"""Differentials with poles along the lifts of Carlson's conics (PART3.md, section 3).

usage:  sage-python conic_poles.py        (modulo p = 524287; about a minute)

The conics Gamma_-: 4(S^2 + SD + D^2) = 3 m^2 and Gamma_+: 4(S^2 - SD + D^2) = 3 m^2 pass through no
triple point and are not branch curves, so a form  omega / c^k  (c the conic form, of weight 4 in
units of h) satisfies (L) and (N) iff omega does: forms with poles of order <= k along the lifts of
a conic are the sections of twist +4k divided by c^k.  With weights a_c along the cell lines:

    omega = P(x; x cross dx) * prod_c z_c^(-a_c) / c^k,   twist n = 2q + 4m - sum a_c - 4k.

Part 1: quadratic differentials (m = 2) on the hourglass surface (cells (1,-1), (-1,1) released:
weight 0 there), twist 0, simple pole along Gamma_-: for every even subset T of the seven cells the
weights are 2 - [c in T], so q = 5 - |T|/2.  The product structure of the hourglass predicts at
least seven such forms (products of 1-forms of the two factors, p_g = 7).
Part 2: the same on the nine-square surface in the characters of the hourglass, and with twist -h
(one more factor z_c in the denominator is not available: twist -1 needs q = 4.5 - |T|/2, |T| odd).
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from symdiff import CELLS  # noqa: E402
from lowq import LowQ  # noqa: E402

RELEASED = ((1, -1), (-1, 1))
HG = [c for c in CELLS if c not in RELEASED]
_cache = {}


def space_dim(q, m, weights):
    if q < 0:
        return 0
    if (q, m) not in _cache:
        _cache[q, m] = LowQ(q, m)
    L = _cache[q, m]
    W = np.eye(L.N0)
    for c in CELLS:
        W = L.restrict(W, c, weights[c])
        if W.shape[1] == 0:
            return 0
    return W.shape[1]


if __name__ == "__main__":
    for label, parity, k in (("twist 0, simple pole along Gamma_-", 0, 1), ("twist -h, simple pole along Gamma_-", 1, 1),
                             ("twist 0, no pole along the conic", 0, 0)):
        total, rows = 0, []
        for r in range(parity, 8, 2):
            for T in itertools.combinations(HG, r):
                weights = {c: (2 - (1 if c in T else 0)) if c in HG else 0 for c in CELLS}
                twist = 0 if parity == 0 else -1
                # n = 2q + 4m - sum a - 4k  =>  q = (n - 8 + sum a + 4k)/2
                twice_q = twist - 8 + sum(weights.values()) + 4 * k
                assert twice_q % 2 == 0
                d = space_dim(twice_q // 2, 2, weights)
                if d:
                    rows.append((T, twice_q // 2, d))
                    total += d
        print("hourglass, m = 2, %s: total dimension %d" % (label, total))
        for T, q, d in rows:
            print("     T = %s  q = %d  dim %d" % (list(T), q, d))
        sys.stdout.flush()
