"""Rank-one test for symmetric m-differentials over V minus the nodes (reflexive forms).

usage:  python3 rankone.py M [PRIME] [NSAMPLES] [--dump]

Let L = sum_T L_T be the space of sections of S^M Omega over V minus the nodes (all 256
characters T of G = {+-1}^9/+-1, M even), omega_i = z^{T_i} P_i(x; w) / prod_c l_c^(M/2).
If omega = sum_i c_i omega_i is a pure M-th power at every point of V, every Hankel 2x2 minor
of omega vanishes identically.  A minor is a quadratic form in c; since
z^T z^T' = z^{T xor T'} prod_{c in T and T'} l_c and the z^U (U even) are independent over
k(P^2), it vanishes iff each isotypic component vanishes:

  (U)   sum_{T xor T' = U}  prod_{c in T and T'} l_c(x) * PolarMinor(P_T, P_T')(x) = 0  for all x.

Each (U) is a family of quadrics in c involving only the monomials c_i c_j with T_i xor T_j = U.
Step 1: for every U != {} the quadrics (U) span ALL monomials c_i c_j with T_i xor T_j = U
        (full column rank of the evaluation matrix) => c_i c_j in the ideal whenever T_i != T_j,
        so a rank-one element lies in a single character space L_T.
Step 2: for every single T, the polynomials prod_{c in T} l_c * PolarMinor(P_i, P_j), i <= j in T,
        are linearly independent => the only rank-one element of L_T is 0.
Both steps are rank computations modulo PRIME; full column rank modulo PRIME implies full column
rank over Q (REPORT.md section 3).  If a block of step 1 is not of full rank it is reported and
the quadric system can be dumped for Singular (--dump).

Output: out/rankone_m{M}_p{PRIME}.json
"""
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
from symdiff import Problem, d4_images, character_orbits  # noqa: E402
from modlin import rank_mod  # noqa: E402
from binforms import forms_at, normalise, polar_minors, minor_pairs  # noqa: E402

def nonzero_reps(m, n, p=524287):
    """D4-orbit representatives of the characters T (|T| = n mod 2) with a non-zero space of sections of
    S^m Omega(n h) over V minus the nodes.  Computed with the line conditions only and cached in out/
    (the same numbers are the 'orb' column of ../../nine/genus-one/data/scan_m*_n*_p524287.json)."""
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    path = os.path.join(HERE, "out", "reps_m%d_n%d_p%d.json" % (m, n, p))
    if os.path.exists(path):
        return json.load(open(path))
    reps = []
    for T, size in character_orbits(n % 2):
        if Problem(m, n, T, p=p).solve(lines_only=True)["orb"] > 0:
            reps.append([list(c) for c in T])
    with open(path, "w") as fh:
        json.dump(reps, fh)
    return reps


def ell(c, a, b, p):
    return (1 + c[0] * a + c[1] * b) % p


def character_spaces(m, n, reps, p, verbose=False):
    """All characters in the D4-orbits of reps; kernel (line conditions only) mod p for each."""
    spaces = []
    for rep in reps:
        for T in sorted(d4_images(tuple(tuple(c) for c in rep))):
            pr = Problem(m, n, T, p=p)
            r = pr.solve(lines_only=True, keep_kernel=True)
            K = r["kernel"]
            if K.shape[1]:
                spaces.append((T, pr, K))
            if verbose:
                print("  T=%s dim=%d (N0=%d)" % (list(T), K.shape[1], pr.N0), flush=True)
    return spaces


def sample_forms(spaces, m, p, nsamples, seed=1):
    """F[s][idx] = normalised binary forms (d x (m+1)) of character idx at sample s."""
    rng = np.random.default_rng(seed)
    pts, F = [], []
    for _ in range(nsamples):
        a, b = (int(v) for v in rng.integers(2, p - 1, size=2))
        pts.append((a, b))
        F.append([normalise(forms_at(pr, K, a, b, p), m, p) for (T, pr, K) in spaces])
    return pts, F


def blocks(spaces):
    """Group unordered pairs of characters (idx <= jdx) by U = T xor T'."""
    by_u = defaultdict(list)
    for i, (T, _, _) in enumerate(spaces):
        for j in range(i, len(spaces)):
            U = tuple(sorted(set(T) ^ set(spaces[j][0])))
            by_u[U].append((i, j))
    return by_u


def block_matrix(spaces, pairs, pts, F, m, p):
    """Evaluation matrix of the quadrics (U) for the given character pairs.
    Columns: monomials c_i c_j (i in T, j in T'; i <= j if T = T')."""
    nmin = len(minor_pairs(m))
    colspec = []
    for (i, j) in pairs:
        di, dj = spaces[i][2].shape[1], spaces[j][2].shape[1]
        if i == j:
            ii, jj = np.triu_indices(di)
        else:
            ii, jj = np.meshgrid(np.arange(di), np.arange(dj), indexing="ij")
            ii, jj = ii.ravel(), jj.ravel()
        colspec.append((i, j, ii, jj))
    ncols = sum(len(ii) for *_, ii, _ in colspec)
    M = np.zeros((len(pts) * nmin, ncols), dtype=np.int64)
    for s, (a, b) in enumerate(pts):
        c0 = 0
        for (i, j, ii, jj) in colspec:
            Ti, Tj = set(spaces[i][0]), set(spaces[j][0])
            w = 1
            for c in Ti & Tj:
                w = w * ell(c, a, b, p) % p
            Q = polar_minors(F[s][i][ii], F[s][j][jj], m, p)
            if i == j:      # coefficient of c_a^2 is minor = polar/2
                Q[ii == jj] = Q[ii == jj] * ((p + 1) // 2) % p
            M[s * nmin:(s + 1) * nmin, c0:c0 + len(ii)] = (Q.T * w) % p
            c0 += len(ii)
    return M, colspec


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    dump = "--dump" in sys.argv
    m = int(args[0])
    p = int(args[1]) if len(args) > 1 else 524287
    reps = nonzero_reps(m, 0, p)
    t0 = time.time()
    spaces = character_spaces(m, 0, reps, p)
    dims = [K.shape[1] for _, _, K in spaces]
    by_u = blocks(spaces)
    nmin = len(minor_pairs(m))
    maxcols = max(sum((dims[i] * (dims[i] + 1) // 2) if i == j else dims[i] * dims[j] for i, j in prs)
                  for prs in by_u.values())
    nsamples = int(args[2]) if len(args) > 2 else maxcols // nmin + 12
    print("m=%d p=%d: %d characters, total dim %d, %d blocks U, max block %d columns, %d samples (%.0fs)"
          % (m, p, len(spaces), sum(dims), len(by_u), maxcols, nsamples, time.time() - t0), flush=True)
    pts, F = sample_forms(spaces, m, p, nsamples)
    print("  forms sampled (%.0fs)" % (time.time() - t0), flush=True)
    # step 1
    bad, total_cols, total_rank = [], 0, 0
    quadrics = {}
    for U, prs in sorted(by_u.items()):
        if not U:
            continue
        M, colspec = block_matrix(spaces, prs, pts, F, m, p)
        rk = rank_mod(M.astype(np.float64), p)
        total_cols += M.shape[1]
        total_rank += rk
        if rk < M.shape[1]:
            bad.append({"U": [list(c) for c in U], "cols": int(M.shape[1]), "rank": int(rk)})
            if dump:
                quadrics[U] = (M, colspec)
    print("  step 1: %d blocks U != {}, columns %d, rank %d, deficient blocks %d (%.0fs)"
          % (len(by_u) - 1, total_cols, total_rank, len(bad), time.time() - t0), flush=True)
    for b in bad[:20]:
        print("    deficient:", b)
    # step 2 (single characters) and the full U = {} block for information
    step2 = []
    for i, (T, _, K) in enumerate(spaces):
        M, _ = block_matrix(spaces, [(i, i)], pts, F, m, p)
        rk = rank_mod(M.astype(np.float64), p)
        step2.append({"T": [list(c) for c in T], "dim": int(K.shape[1]), "cols": int(M.shape[1]), "rank": int(rk)})
    bad2 = [r for r in step2 if r["rank"] < r["cols"]]
    M0, _ = block_matrix(spaces, by_u[()], pts, F, m, p)
    rk0 = rank_mod(M0.astype(np.float64), p)
    print("  step 2: %d characters, deficient %d;  full U={} block: %d columns, rank %d (%.0fs)"
          % (len(step2), len(bad2), M0.shape[1], rk0, time.time() - t0), flush=True)
    for b in bad2:
        print("    deficient:", b)
    res = {"m": m, "p": p, "nsamples": nsamples, "characters": len(spaces), "dim": int(sum(dims)),
           "step1_blocks": len(by_u) - 1, "step1_columns": int(total_cols), "step1_rank": int(total_rank),
           "step1_deficient": bad, "step2": step2, "step2_deficient": bad2,
           "U0_columns": int(M0.shape[1]), "U0_rank": int(rk0),
           "no_rank_one": (not bad) and (not bad2), "seconds": round(time.time() - t0, 1)}
    print("NO RANK-ONE ELEMENT (proved modulo the lifting argument)" if res["no_rank_one"]
          else "inconclusive: deficient blocks remain", flush=True)
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    with open(os.path.join(HERE, "out", "rankone_m%d_p%d.json" % (m, p)), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
