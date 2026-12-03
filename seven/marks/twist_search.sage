# Seven-square boards with a fixed D-class n and a D-axis pair of marks.
#
# Scale the board so that D = n (any rational board with D in the class n*Q^2 scales
# to this; squares stay squares). Two complete rows i < i' of squares are exactly
# two points A, B of 2E_n(Q), E_n: y^2 = x^3 - n^2 x, with x(A) = m + iS, x(B) = m + i'S
# (Robertson's halving criterion: x, x - n, x + n all squares <=> the point is a double).
# The seventh square is one cell of the third row:
#   rows {0,1}:  m = x(A), S = x(B) - x(A); seventh cell m - S + jD = 2x(A) - x(B) + j n
#                (j = -1, +1: orbit 1; j = 0: orbit 2)
#   rows {-1,1}: m = (x(A)+x(B))/2;            seventh cell m + jD = (x(A)+x(B))/2 + j n
#                (j = 0: orbit 8; j = -1, +1: orbit 7)
# Rows {-1,0} are rows {0,1} after S -> -S. We enumerate A = 2(a1 G1 + a2 G2) for a basis
# G1, G2 of E_n(Q) mod torsion (rank 2 assumed and checked) with |a1|,|a2| <= N, up to sign,
# and all ordered pairs (A, B), A != +-B. Exact squareness test after a modular prefilter.
#
# Usage: nice -n 19 timeout 1800 sage twist_search.sage n N
import sys
n = Integer(sys.argv[1]); N = Integer(sys.argv[2])
E = EllipticCurve([-n^2, 0])
G = E.gens()
assert len(G) == 2, ("rank", len(G))
pts = {}
for a1 in range(-N, N+1):
    for a2 in range(0, N+1):
        if a2 == 0 and a1 <= 0:
            continue                      # one representative of +-
        A = 2*(a1*G[0] + a2*G[1])
        pts[(a1, a2)] = A[0]
keys = list(pts)
primes = [p for p in primes_first_n(40) if p > 3 and n % p]
def ok_mod(vals):
    return all(kronecker(v, p) >= 0 for v, p in vals)
# residues of x(A) mod p (None if p divides the denominator)
res = {k: [(Integer(x.numerator()) * inverse_mod(x.denominator(), p)) % p
           if x.denominator() % p else None for p in primes] for k, x in pts.items()}
funcs = [("rows{0,1}", j, lambda xa, xb, j=j: 2*xa - xb + j*n) for j in (-1, 0, 1)] + \
        [("rows{-1,1}", j, lambda xa, xb, j=j: (xa + xb)/2 + j*n) for j in (-1, 0, 1)]
found = []
tested = 0
for ka in keys:
    for kb in keys:
        if ka == kb:
            continue
        xa, xb = pts[ka], pts[kb]
        ra, rb = res[ka], res[kb]
        for name, j, f in funcs:
            if name == "rows{-1,1}" and keys.index(ka) > keys.index(kb):
                continue                  # symmetric in A, B
            tested += 1
            bad = False
            for t, p in enumerate(primes):
                if ra[t] is None or rb[t] is None:
                    continue
                v = (2*ra[t] - rb[t] + j*n) % p if name == "rows{0,1}" else \
                    ((ra[t] + rb[t]) * inverse_mod(2, p) + j*n) % p
                if kronecker(v, p) < 0:
                    bad = True
                    break
            if bad:
                continue
            val = f(xa, xb)
            if val.is_square():
                if name == "rows{0,1}":
                    m, S = xa, xb - xa
                else:
                    m, S = (xa + xb)/2, (xb - xa)/2
                cells = [m + i*S + jj*n for i in (-1, 0, 1) for jj in (-1, 0, 1)]
                nsq = sum(1 for c in cells if c.is_square())
                found.append((name, j, ka, kb, m, S, nsq, len(set(cells)) == 9))
print("n =", n, "N =", N, "generators", G, "points", len(keys), "tests", tested)
for f in found:
    print(f)
EOF_MARKER = None
