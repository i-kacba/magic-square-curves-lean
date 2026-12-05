"""Second stage of the rank-one test when some blocks of step 1 are deficient.

usage:  python3 rankone_support.py M [PRIME]

For c in the rank-one locus, the vector (c_i c_j) of every block U lies in the right kernel Lambda_U
of the evaluation matrix of the quadrics (U).  If Lambda_U vanishes on all monomials of a pair of
characters (T, T') (T xor T' = U), then c_T (x) c_T' = 0, i.e. c_T = 0 or c_T' = 0.  So the support
{T : c_T != 0} of a rank-one element is a clique of the graph whose edges are the pairs touched by
some Lambda_U (and, by step 2 of rankone.py, has at least two elements).  This script lists the
touched pairs and all cliques of size >= 2 (maximal ones), and dumps, for each maximal clique, the
quadric system restricted to it (all blocks, including U = {}) for an exact solve in Singular.

Output: out/support_m{M}_p{PRIME}.json and out/clique_m{M}_p{PRIME}_{k}.sing
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
sys.path.insert(0, HERE)
from modlin import nullspace_mod, rank_mod  # noqa: E402
from rankone import nonzero_reps, character_spaces, sample_forms, blocks, block_matrix, minor_pairs  # noqa: E402


def maximal_cliques(nodes, adj):
    """Bron-Kerbosch."""
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(sorted(R))
            return
        for v in list(P):
            bk(R | {v}, P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}
    bk(set(), set(nodes), set())
    return out


def main():
    m = int(sys.argv[1])
    p = int(sys.argv[2]) if len(sys.argv) > 2 else 524287
    reps = nonzero_reps(m, 0, p)
    t0 = time.time()
    spaces = character_spaces(m, 0, reps, p)
    dims = [K.shape[1] for _, _, K in spaces]
    by_u = blocks(spaces)
    nmin = len(minor_pairs(m))
    maxcols = max(sum((dims[i] * (dims[i] + 1) // 2) if i == j else dims[i] * dims[j] for i, j in prs)
                  for prs in by_u.values())
    nsamples = maxcols // nmin + 24          # more samples than rankone.py: deficiency must be stable
    pts, F = sample_forms(spaces, m, p, nsamples, seed=3)
    print("sampled %d points (%.0fs)" % (nsamples, time.time() - t0), flush=True)
    touched = set()
    deficient = []
    kernels = {}
    for U, prs in sorted(by_u.items()):
        if not U:
            continue
        M, colspec = block_matrix(spaces, prs, pts, F, m, p)
        Nk, _ = nullspace_mod(M.astype(np.float64), p)
        if Nk.shape[1] == 0:
            continue
        kernels[U] = (Nk, colspec)
        c0 = 0
        hit = []
        for (i, j, ii, jj) in colspec:
            seg = Nk[c0:c0 + len(ii)]
            if np.any(seg):
                touched.add((min(i, j), max(i, j)))
                hit.append((i, j))
            c0 += len(ii)
        deficient.append({"U": [list(c) for c in U], "defect": int(Nk.shape[1]),
                          "pairs_touched": [[list(spaces[i][0]), list(spaces[j][0])] for i, j in hit]})
    print("deficient blocks: %d, touched pairs: %d (%.0fs)" % (len(deficient), len(touched), time.time() - t0),
          flush=True)
    for d in deficient:
        print("  U=%s defect %d, pairs %s" % (d["U"], d["defect"], d["pairs_touched"]))
    nodes = sorted({i for e in touched for i in e})
    adj = {v: set() for v in nodes}
    for i, j in touched:
        if i != j:
            adj[i].add(j)
            adj[j].add(i)
    cliques = [c for c in maximal_cliques(nodes, adj) if len(c) >= 2]
    print("maximal cliques of size >= 2: %d; sizes %s" % (len(cliques), sorted(len(c) for c in cliques)))
    res = {"m": m, "p": p, "nsamples": nsamples, "deficient": deficient,
           "cliques": [[list(spaces[i][0]) for i in c] for c in cliques],
           "clique_dims": [[int(dims[i]) for i in c] for c in cliques]}
    with open(os.path.join(HERE, "out", "support_m%d_p%d.json" % (m, p)), "w") as fh:
        json.dump(res, fh, indent=1)
    # dump the restricted quadric systems for Singular
    for k, cl in enumerate(cliques):
        var = {}
        for i in cl:
            for a in range(dims[i]):
                var[(i, a)] = len(var)
        polys = []
        sub = set(cl)
        for U, prs in by_u.items():
            prs2 = [(i, j) for (i, j) in prs if i in sub and j in sub]
            if not prs2:
                continue
            M, colspec = block_matrix(spaces, prs2, pts, F, m, p)
            # row-reduce: independent quadrics only
            from symdiff import rref_mod
            Rm, piv = rref_mod(M, p)
            mons = []
            for (i, j, ii, jj) in colspec:
                for a, b in zip(ii, jj):
                    mons.append((var[(i, int(a))], var[(j, int(b))]))
            for row in Rm:
                terms = []
                for col in np.flatnonzero(row):
                    u, v = mons[col]
                    terms.append("%d*x(%d)*x(%d)" % (int(row[col]), u + 1, v + 1))
                polys.append("+".join(terms))
        path = os.path.join(HERE, "out", "clique_m%d_p%d_%d.sing" % (m, p, k))
        with open(path, "w") as fh:
            fh.write("// clique %s, dims %s\n" % ([list(spaces[i][0]) for i in cl], [dims[i] for i in cl]))
            fh.write("ring r = %d, (x(1..%d)), dp;\n" % (p, len(var)))
            fh.write("ideal I =\n" + ",\n".join(polys) + ";\n")
            fh.write("option(redSB);\nideal G = std(I);\n")
            fh.write('print("vars " + string(nvars(r)) + "  gens " + string(size(I)) + "  dim " + string(dim(G)));\n')
            fh.write("quit;\n")
        print("  clique %d: %d variables, %d quadrics -> %s" % (k, len(var), len(polys), os.path.basename(path)))


if __name__ == "__main__":
    main()
