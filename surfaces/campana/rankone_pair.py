"""Rank-one test on L_M + T_S (forms on the double cover X_S = X / ker chi_S), for given S.

usage:  python3 rankone_pair.py M S [S ...]        S = comma-separated grid-line indices

This is the case of a fibration of X whose stabiliser in H has index <= 2 (its form lies in
L_M + T_S, S the non-trivial character trivial on the stabiliser).  omega = w + t, w in L_M
(reflexive forms of V), t = psi / sqrt(f_S) in T_S.  Hankel minors split by H-character:
  U' = S  : PolarMinor(w, psi)                       (cross terms)
  U' = {} : Minor(w) + Minor(psi) / f_S
and further by characters of G'_S = {eps constant on every line of S} (it acts linearly on the
psi-model; the label of a product is the coset of T xor T' modulo the pairs of cells of the lines).
Step A: all U' = S blocks of full rank  =>  w (x) t = 0  =>  w = 0 or t = 0.
        (w = 0 excluded: rankone.py / rankone_support.py; t = 0 leaves t alone.)
Step B: t alone: cross-label blocks of Minor(psi) full => support in one G'_S-block of T_S;
        each block alone: polar minors independent => t = 0.
Deficient blocks are reported (and dumped for Singular as in rankone_support.py).
All modulo p = 524287, points of V(F_p) with random root signs.
"""
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
sys.path.insert(0, HERE)
from symdiff import CELLS, GRID_LINES, rref_mod  # noqa: E402
from modlin import rank_mod  # noqa: E402
from binforms import normalise, polar_minors, minor_pairs  # noqa: E402
from twist import ambient, solve_S, mask  # noqa: E402
from rankone import nonzero_reps, character_spaces  # noqa: E402
from cover_eval import random_point, eval_component  # noqa: E402

p = 524287


def coset_root_fn(S):
    parent = list(range(512))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for li in S:
        P, M, Q = GRID_LINES[li]
        for pair in ((P, M), (M, Q)):
            pm = mask(pair)
            for msk in range(512):
                ra, rb = find(msk), find(msk ^ pm)
                if ra != rb:
                    parent[ra] = rb
    return find


def main():
    m = int(sys.argv[1])
    Ss = [tuple(int(v) for v in s.split(",")) for s in sys.argv[2:]]
    t0 = time.time()
    reps = nonzero_reps(m, 0, p)
    sp0 = character_spaces(m, 0, reps, p)
    w_terms, w_labels, c0 = [], [], 0
    dimw = sum(K.shape[1] for _, _, K in sp0)
    for T, pr, K in sp0:
        C = np.zeros((K.shape[1], dimw), dtype=np.int64)
        C[:, c0:c0 + K.shape[1]] = np.eye(K.shape[1], dtype=np.int64)
        w_terms.append((mask(T), pr, K, C))
        w_labels += [mask(T)] * K.shape[1]
        c0 += K.shape[1]
    w_labels = np.array(w_labels)
    nmin = len(minor_pairs(m))
    results = []
    pre = []
    for S in Ss:
        n = len(S) // 2
        amb = ambient(m, n, p, verbose=False)
        dS, _ = solve_S(list(S), amb, m, n, p)
        pre.append((S, amb, dS, solve_S.kept))
        print("  T_S for %s: dim %d (%.0fs)" % (list(S), dS, time.time() - t0), flush=True)
    NPMAX = max(dimw * d // 8 for _, _, d, _ in pre) // nmin + 40
    rng = np.random.default_rng(29)
    PTS = [random_point(rng) for _ in range(NPMAX)]
    WF = [normalise(eval_component(w_terms, dimw, m, a, b, lv, z), m, p) for (a, b, lv, z) in PTS]
    print("  %d points, W evaluated (%.0fs)" % (NPMAX, time.time() - t0), flush=True)
    for S, amb, dS, kept in pre:
        n = len(S) // 2
        t_terms, t_labels, c0 = [], [], 0
        for block, offsets, Kb in kept:
            for msk in block:
                pr, Kc = amb[msk]
                d = Kc.shape[1]
                C = np.zeros((d, dS), dtype=np.int64)
                C[:, c0:c0 + Kb.shape[1]] = Kb[offsets[msk]:offsets[msk] + d]
                if np.any(C):
                    t_terms.append((msk, pr, Kc, C))
            t_labels += [block[0]] * Kb.shape[1]
            c0 += Kb.shape[1]
        t_labels = np.array(t_labels)
        find = coset_root_fn(S)
        # step A groups: label of (i in w, j in t)
        groupsA = defaultdict(list)
        for i in range(dimw):
            for j in range(dS):
                groupsA[find(int(w_labels[i]) ^ int(t_labels[j]))].append((i, j))
        groupsB = defaultdict(list)
        for j in range(dS):
            for jj in range(j, dS):
                groupsB[find(int(t_labels[j]) ^ int(t_labels[jj]))].append((j, jj))
        maxc = max(max(len(v) for v in groupsA.values()), max(len(v) for v in groupsB.values()))
        npts = min(maxc // nmin + 25, NPMAX)
        if maxc // nmin + 25 > NPMAX:
            print("    warning: block of %d columns, only %d points" % (maxc, NPMAX), flush=True)
        Wf, Tf, fS = WF[:npts], [], []
        for (a, b, lv, z) in PTS[:npts]:
            Tf.append(normalise(eval_component(t_terms, dS, m, a, b, lv, z), m, p))
            f = 1
            for li in S:
                P, M, Q = GRID_LINES[li]
                f = f * ((2 * z[M] - z[P] - z[Q]) % p) % p
            fS.append(pow(f, -1, p))

        def rank_of(pairs, left, right, weights):
            ii = np.array([a for a, _ in pairs])
            jj = np.array([b for _, b in pairs])
            M = np.zeros((npts * nmin, len(pairs)), dtype=np.int64)
            for s in range(npts):
                Q = polar_minors(left[s][ii], right[s][jj], m, p)
                if left is right:   # coefficient of c_a^2 is minor = polar/2
                    Q[ii == jj] = Q[ii == jj] * ((p + 1) // 2) % p
                M[s * nmin:(s + 1) * nmin] = (Q.T * weights[s]) % p
            return rank_mod(M.astype(np.float64), p), M

        ones = [1] * npts
        defA = []
        for lab, prs in groupsA.items():
            rk, _ = rank_of(prs, Wf, Tf, ones)
            if rk < len(prs):
                defA.append((lab, len(prs), rk))
        zero_label = find(0)
        defB1, defB2 = [], []
        for lab, prs in groupsB.items():
            rk, _ = rank_of(prs, Tf, Tf, fS)
            if rk < len(prs):
                (defB2 if lab == zero_label else defB1).append((lab, len(prs), rk))
        # B2 must be tested block by block (single G'_S-block of T_S)
        defB2_single = []
        for blk in sorted(set(int(v) for v in t_labels)):
            idx = [j for j in range(dS) if int(t_labels[j]) == blk]
            prs = [(j, jj) for a_, j in enumerate(idx) for jj in idx[a_:]]
            rk, _ = rank_of(prs, Tf, Tf, fS)
            if rk < len(prs):
                defB2_single.append((blk, len(idx), len(prs), rk))
        ok = not defA and not defB1 and not defB2_single
        rec = {"S": list(S), "dim_T_S": dS, "dim_L": dimw, "npts": npts,
               "stepA_groups": len(groupsA), "stepA_deficient": defA,
               "stepB_cross_groups": len(groupsB) - 1, "stepB_cross_deficient": defB1,
               "stepB_single_blocks_deficient": defB2_single, "no_rank_one": ok,
               "seconds": round(time.time() - t0, 1)}
        results.append(rec)
        print("S=%s: dim T_S %d; step A %d groups, deficient %d; step B cross deficient %d, single-block deficient %d -> %s (%.0fs)"
              % (list(S), dS, len(groupsA), len(defA), len(defB1), len(defB2_single),
                 "NO RANK-ONE in L+T_S" if ok else "inconclusive", time.time() - t0), flush=True)
        for d in (defA[:5] + defB1[:5] + defB2_single[:5]):
            print("    deficient:", d)
        out = os.path.join(HERE, "out", "pair_m%d.json" % m)
        old = json.load(open(out)) if os.path.exists(out) else []
        old = [r for r in old if r["S"] != list(S)] + [rec]
        with open(out, "w") as fh:
            json.dump(old, fh, indent=1)


if __name__ == "__main__":
    main()
