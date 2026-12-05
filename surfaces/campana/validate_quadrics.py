"""Control for the quadric polynomials written to Singular (coefficient convention).

The rank-one vector of (theta_g + theta_g')^2 in L_{} + L_{g xor g'} (S^2 Omega(2h), validate.py A)
must satisfy every quadric row produced by rankone.block_matrix, i.e. M @ (c_i c_j) = 0 for all blocks.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib")); sys.path.insert(0, HERE)
import validate as V
from rankone import blocks, block_matrix, sample_forms
p = V.p
g = tuple((i, -1) for i in (-1, 0, 1)); gp = tuple((-1, j) for j in (-1, 0, 1))
Xg, Xgp = V.triple_point(g), V.triple_point(gp)
T0, T1 = (), tuple(sorted(set(g) ^ set(gp)))
pr0, K0 = V.space(2, 2, T0); pr1, K1 = V.space(2, 2, T1)
pe = lambda cells: (lambda a, b: int(np.prod([V.ell(c, a, b) for c in cells], dtype=object) % p))
not_g = [c for c in V.CELLS if c not in g]; not_gp = [c for c in V.CELLS if c not in gp]
nb = [c for c in V.CELLS if c not in g and c not in gp]
c_gg = V.coords_in(pr0, K0, lambda a, b: V.explicit_form(pe(not_g), [Xg, Xg], a, b, 2), 2)
c_pp = V.coords_in(pr0, K0, lambda a, b: V.explicit_form(pe(not_gp), [Xgp, Xgp], a, b, 2), 2)
c_gp = V.coords_in(pr1, K1, lambda a, b: V.explicit_form(pe(nb), [Xg, Xgp], a, b, 2), 2)
c = [(c_gg + c_pp) % p, (2 * c_gp) % p]
spaces = [(T0, pr0, K0), (T1, pr1, K1)]
pts, F = sample_forms(spaces, 2, p, 40)
worst = 0
for U, prs in blocks(spaces).items():
    M, colspec = block_matrix(spaces, prs, pts, F, 2, p)
    v = np.concatenate([(c[i][ii] * c[j][jj]) % p for (i, j, ii, jj) in colspec])
    r = (M.astype(object).dot(v.astype(object))) % p
    worst = max(worst, int(np.count_nonzero(r)))
    print("block |U|=%d: %d rows, non-zero residuals %d" % (len(U), M.shape[0], np.count_nonzero(r)))
# the old convention (polar on the diagonal) must fail
M, colspec = block_matrix(spaces, blocks(spaces)[()], pts, F, 2, p)
v = np.concatenate([(c[i][ii] * c[j][jj]) % p * np.where(ii == jj, 2, 1) for (i, j, ii, jj) in colspec])
print("old convention, U={}: non-zero residuals", np.count_nonzero((M.astype(object).dot(v.astype(object))) % p))
print("quadric control passed" if worst == 0 else "QUADRIC CONTROL FAILED")
