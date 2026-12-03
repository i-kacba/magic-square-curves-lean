#!/usr/bin/env python3
"""Exact inertia of the intersection matrix posted with arXiv:2609.09351v1, and of the locally corrected matrix.

The two input files, Comps.m and IntersectionMatrix.m, are not part of this repository; they are in
https://github.com/BenSinger2005/A-Geometric-Approach-to-3-x-3-Magic-Squares-of-Squares
(commit 558c99945561bc3eb7a07c01c2ce72798b9cfea7).  Run from the repository root (about one minute):

    .venv/bin/python papers/picard-numbers/posted_matrix.py DIRECTORY_WITH_THE_TWO_FILES

The corrections are those of reviews/picard-conflict/check_matrix.py (multiplicities of the curves at the 256
nodes read off from the posted equations; Lemma 9.2 of the paper).  Rank and inertia are computed exactly: the
block of the 256 exceptional curves is eliminated by a Schur complement, a non-singular principal minor of
maximal size is selected by row reduction, and the signs of its eigenvalues are counted from the sign changes
of the coefficients of its characteristic polynomial (all eigenvalues are real).
Expected output: posted matrix rank 518, inertia (63, 455); corrected matrix rank 424, inertia (1, 423).
"""
import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
from flint import fmpz_mat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
spec = importlib.util.spec_from_file_location("cm", os.path.join(ROOT, "reviews", "picard-conflict", "check_matrix.py"))
cm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cm)

comp, matrix = cm.read_inputs(Path(sys.argv[1]))
n = len(comp)
mult = cm.node_multiplicities(comp, matrix[:n, n:])
affected = (mult == 2).sum(axis=1)
parity = mult % 2
corrected = matrix.copy()
corrected[:n, :n] += (mult @ mult.T - parity @ parity.T) // 2
np.fill_diagonal(corrected[:n, :n], matrix[:n, :n].diagonal() - 2 * affected)
corrected[:n, n:] = mult
corrected[n:, :n] = mult.T


def inertia(M):
    A, C = M[:n, :n], M[:n, n:]
    assert np.array_equal(M[n:, n:], -2 * np.eye(256, dtype=np.int64))
    S = 2 * A + C @ C.T                       # twice the Schur complement of the block -2 Id
    R, _den, rk = fmpz_mat(S.tolist()).rref()
    piv, row = [], 0
    for col in range(n):
        if row < rk and R[row, col] != 0:
            piv.append(col)
            row += 1
    sub = fmpz_mat(S[np.ix_(piv, piv)].tolist())
    assert len(piv) == rk and sub.det() != 0
    coeffs = [int(c) for c in sub.charpoly().coeffs() if c != 0]
    positive = sum(1 for a, b in zip(coeffs, coeffs[1:]) if (a > 0) != (b > 0))
    return 256 + rk, positive, 256 + rk - positive


for label, M, expected in (("posted", matrix, (518, 63, 455)), ("corrected", corrected, (424, 1, 423))):
    rank, pos, neg = inertia(M)
    print("%-9s matrix: rank %d, inertia (%d, %d)" % (label, rank, pos, neg))
    assert (rank, pos, neg) == expected
print("negative off-diagonal entries of the corrected matrix:",
      int(sum(corrected[i, j] < 0 for i in range(n) for j in range(i))))
