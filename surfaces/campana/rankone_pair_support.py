"""Second stage of rankone_pair.py for an S whose step A or step B has deficient blocks.

usage:  python3 rankone_pair_support.py M S

omega = w + psi/sqrt(f_S), w in L_M (coefficients c_w), psi in T_S (coefficients c_t).
(1) both parts non-zero: for every step-A group, (c_i c_j) lies in the kernel of its evaluation matrix,
    so c_i c_j = 0 for every pair (i, j) not touched by a kernel.  Hence supp(c_w) is inside A* (W indices
    touched) and supp(c_t) inside B*.  The full quadric system restricted to A* u B* (step-A cross quadrics
    and the H-invariant component Minor(w) + Minor(psi)/f_S) is written for Singular.
(2) c_w = 0: the step-B single blocks that were deficient are written for Singular (Minor(psi)/f_S only).
Output: out/pairsupp_m{M}_S{..}_{k}.sing; run with Singular, dim 0 = only the origin.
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
from symdiff import GRID_LINES, rref_mod  # noqa: E402
from modlin import nullspace_mod  # noqa: E402
from binforms import normalise, polar_minors, minor_pairs  # noqa: E402
from twist import ambient, solve_S, mask  # noqa: E402
from rankone import nonzero_reps, character_spaces  # noqa: E402
from cover_eval import random_point, eval_component  # noqa: E402
from rankone_pair import coset_root_fn  # noqa: E402

p = 524287


def write_sing(path, nvar, polys, comment):
    with open(path, "w") as fh:
        fh.write("// %s\n" % comment)
        fh.write("ring r = %d, (x(1..%d)), dp;\nideal I =\n%s;\n" % (p, nvar, ",\n".join(polys)))
        fh.write('option(redSB);\nideal G = std(I);\nprint("vars " + string(nvars(r)) + "  gens " + string(size(I)) + "  dim " + string(dim(G)));\nquit;\n')


def rows_to_polys(M, mons):
    Rm, piv = rref_mod(M, p)
    return ["+".join("%d*x(%d)*x(%d)" % (int(row[c]), mons[c][0] + 1, mons[c][1] + 1) for c in np.flatnonzero(row))
            for row in Rm]


def main():
    m = int(sys.argv[1])
    S = tuple(int(v) for v in sys.argv[2].split(","))
    t0 = time.time()
    reps = nonzero_reps(m, 0, p)
    sp0 = character_spaces(m, 0, reps, p)
    dimw = sum(K.shape[1] for _, _, K in sp0)
    w_terms, w_labels, c0 = [], [], 0
    for T, pr, K in sp0:
        C = np.zeros((K.shape[1], dimw), dtype=np.int64)
        C[:, c0:c0 + K.shape[1]] = np.eye(K.shape[1], dtype=np.int64)
        w_terms.append((mask(T), pr, K, C))
        w_labels += [mask(T)] * K.shape[1]
        c0 += K.shape[1]
    n = len(S) // 2
    amb = ambient(m, n, p, verbose=False)
    dS, _ = solve_S(list(S), amb, m, n, p)
    t_terms, t_labels, c0 = [], [], 0
    for block, offsets, Kb in solve_S.kept:
        for msk in block:
            pr, Kc = amb[msk]
            d = Kc.shape[1]
            C = np.zeros((d, dS), dtype=np.int64)
            C[:, c0:c0 + Kb.shape[1]] = Kb[offsets[msk]:offsets[msk] + d]
            if np.any(C):
                t_terms.append((msk, pr, Kc, C))
        t_labels += [block[0]] * Kb.shape[1]
        c0 += Kb.shape[1]
    find = coset_root_fn(S)
    nmin = len(minor_pairs(m))
    groupsA = defaultdict(list)
    for i in range(dimw):
        for j in range(dS):
            groupsA[find(w_labels[i] ^ t_labels[j])].append((i, j))
    maxA = max(len(v) for v in groupsA.values())
    npts = maxA // nmin + 60
    rng = np.random.default_rng(31)
    PTS = [random_point(rng) for _ in range(npts)]
    Wf = [normalise(eval_component(w_terms, dimw, m, a, b, lv, z), m, p) for (a, b, lv, z) in PTS]
    Tf = [normalise(eval_component(t_terms, dS, m, a, b, lv, z), m, p) for (a, b, lv, z) in PTS]
    fS = []
    for (a, b, lv, z) in PTS:
        f = 1
        for li in S:
            P, M, Q = GRID_LINES[li]
            f = f * ((2 * z[M] - z[P] - z[Q]) % p) % p
        fS.append(pow(f, -1, p))
    print("S=%s: dim T_S %d, %d points (%.0fs)" % (list(S), dS, npts, time.time() - t0), flush=True)

    def evmat(pairs, left, right, weights, np_=npts):
        ii = np.array([a for a, _ in pairs])
        jj = np.array([b for _, b in pairs])
        M = np.zeros((np_ * nmin, len(pairs)), dtype=np.int64)
        for s in range(np_):
            Q = polar_minors(left[s][ii], right[s][jj], m, p)
            if left is right:       # coefficient of c_a^2 is minor = polar/2
                Q[ii == jj] = Q[ii == jj] * ((p + 1) // 2) % p
            M[s * nmin:(s + 1) * nmin] = (Q.T * weights[s]) % p
        return M

    touched = []
    for lab, prs in groupsA.items():
        M = evmat(prs, Wf, Tf, [1] * npts)
        N, _ = nullspace_mod(M.astype(np.float64), p)
        if N.shape[1]:
            hit = [prs[k] for k in range(len(prs)) if np.any(N[k])]
            touched += hit
            print("  step A group %d: %d columns, defect %d, touched pairs %d" % (lab, len(prs), N.shape[1], len(hit)),
                  flush=True)
    Astar = sorted({i for i, _ in touched})
    Bstar = sorted({j for _, j in touched})
    print("  A* = %d W-coordinates, B* = %d T-coordinates" % (len(Astar), len(Bstar)), flush=True)
    files = []
    if touched:
        var = {("w", i): k for k, i in enumerate(Astar)}
        var.update({("t", j): len(Astar) + k for k, j in enumerate(Bstar)})
        nv = len(var)
        polys = []
        # cross quadrics, restricted
        cross = [(i, j) for i in Astar for j in Bstar]
        for lab in set(find(w_labels[i] ^ t_labels[j]) for i, j in cross):
            prs = [(i, j) for (i, j) in cross if find(w_labels[i] ^ t_labels[j]) == lab]
            M = evmat(prs, Wf, Tf, [1] * npts)
            polys += rows_to_polys(M, [(var[("w", i)], var[("t", j)]) for i, j in prs])
        # invariant component Minor(w) + Minor(psi)/f_S, restricted (all labels together)
        ww = [(Astar[a], Astar[b]) for a in range(len(Astar)) for b in range(a, len(Astar))]
        tt = [(Bstar[a], Bstar[b]) for a in range(len(Bstar)) for b in range(a, len(Bstar))]
        need = (len(ww) + len(tt)) // nmin + 30
        np2 = min(need, npts)
        Mw = evmat(ww, Wf, Wf, [1] * npts, np2) if ww else np.zeros((np2 * nmin, 0), dtype=np.int64)
        Mt = evmat(tt, Tf, Tf, fS, np2) if tt else np.zeros((np2 * nmin, 0), dtype=np.int64)
        M = np.concatenate([Mw, Mt], axis=1)
        mons = [(var[("w", a)], var[("w", b)]) for a, b in ww] + [(var[("t", a)], var[("t", b)]) for a, b in tt]
        polys += rows_to_polys(M, mons)
        path = os.path.join(HERE, "out", "pairsupp_m%d_S%s_both.sing" % (m, "-".join(map(str, S))))
        write_sing(path, nv, polys, "S=%s both parts: A*=%d, B*=%d, invariant part from %d points" % (list(S), len(Astar), len(Bstar), np2))
        files.append(path)
        if np2 < need:
            print("  warning: invariant part sampled at %d < %d points" % (np2, need), flush=True)
    # step B single blocks
    for blk in sorted(set(t_labels)):
        idx = [j for j in range(dS) if t_labels[j] == blk]
        prs = [(a, b) for k, a in enumerate(idx) for b in idx[k:]]
        M = evmat(prs, Tf, Tf, fS)
        N, _ = nullspace_mod(M.astype(np.float64), p)
        if N.shape[1]:
            var = {j: k for k, j in enumerate(idx)}
            polys = rows_to_polys(M, [(var[a], var[b]) for a, b in prs])
            path = os.path.join(HERE, "out", "pairsupp_m%d_S%s_block%d.sing" % (m, "-".join(map(str, S)), blk))
            write_sing(path, len(idx), polys, "S=%s T_S block %d alone (%d coordinates)" % (list(S), blk, len(idx)))
            files.append(path)
            print("  step B block %d: %d coordinates, defect %d -> %s" % (blk, len(idx), N.shape[1], os.path.basename(path)),
                  flush=True)
    print("files:", [os.path.basename(f) for f in files], "(%.0fs)" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
