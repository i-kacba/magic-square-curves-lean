# Independent check of frobenius.py: a_q(T) by direct enumeration in Sage's GF(q).
# Usage: sage check_frobenius.sage P K   (prints a_{p^k}(T) for the 16 labels)
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0])))
from grid import CELLS, ROMAN, bremner_label
from itertools import combinations

p = int(sys.argv[1]); K = int(sys.argv[2])
reps = {}
for c in combinations(range(9), 6):
    reps.setdefault(bremner_label(set(c)), c)
F = GF(p**K, 'w')
pts = list(ProjectiveSpace(F, 2).rational_points())
out = {}
for lab in ROMAN:
    T = reps[lab]
    s = 0
    for P in pts:
        m, S, D = P
        v = prod(m + CELLS[c][0]*S + CELLS[c][1]*D for c in T)
        if v != 0:
            s += 1 if v.is_square() else -1
    out[lab] = s
print(f"{p}^{K}", out)
