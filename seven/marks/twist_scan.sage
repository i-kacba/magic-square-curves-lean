# Scan of D-classes: for every squarefree n <= NMAX whose congruent-number curve
# E_n: y^2 = x^3 - n^2 x has PARI ellrank lower bound >= 2, take the points PARI returns,
# saturate them, and search pairs A, B in 2*<basis> (coefficients |a_k| <= N, all basis
# vectors if the rank is 2, the first three if larger) for seven-square boards in the four
# orbits with a D-axis pair (same tests as twist_search.sage).
# Usage: sage twist_scan.sage NMAX N
import sys
NMAX, N = Integer(sys.argv[1]), Integer(sys.argv[2])
from itertools import product
hits = []
scanned = 0
for n in range(5, NMAX + 1):
    if not Integer(n).is_squarefree():
        continue
    E = EllipticCurve([-n^2, 0])
    pe = pari(E)
    r = pari.ellrank(pe)
    if Integer(r[0]) < 2:
        continue
    pts = pari.ellsaturation(pe, r[3], 100)
    gens = [E(QQ(P[0]), QQ(P[1])) for P in pts][:3]
    scanned += 1
    k = len(gens)
    Nk = N if k == 2 else min(N, 3)
    xs = {}
    for c in product(range(-Nk, Nk + 1), repeat=k):
        if all(t == 0 for t in c):
            continue
        first = next(t for t in c if t != 0)
        if first < 0:
            continue
        A = 2 * sum(t * g for t, g in zip(c, gens))
        if A.is_zero():
            continue
        xs[c] = A[0]
    keys = list(xs)
    for ia, ka in enumerate(keys):
        xa = xs[ka]
        for ib, kb in enumerate(keys):
            if ia == ib:
                continue
            xb = xs[kb]
            if xa == xb:
                continue
            for j in (-1, 0, 1):
                for name, val in (("rows{0,1}", 2*xa - xb + j*n), ("rows{-1,1}", (xa + xb)/2 + j*n)):
                    if name == "rows{-1,1}" and ia > ib:
                        continue
                    if val > 0 and val.is_square():
                        if name == "rows{0,1}":
                            m, S = xa, xb - xa
                        else:
                            m, S = (xa + xb)/2, (xb - xa)/2
                        cells = [m + i*S + jj*n for i in (-1, 0, 1) for jj in (-1, 0, 1)]
                        nsq = sum(1 for c in cells if c > 0 and c.is_square())
                        hits.append((n, name, j, ka, kb, m, S, nsq, len(set(cells)) == 9))
                        print("HIT", hits[-1], flush=True)
print("classes scanned:", scanned, "hits:", len(hits))
