# Genus of the seven-square lifts of elliptic translates in E x E (REPORT.md, sections 1-2).
#
# Model (REPORT.md, Proposition 1): for the configuration "rows i0 < i1 complete plus one cell"
# the seven-square surface, after adjoining sqrt(D), is birational to the double cover
#     W:  w^2 = h(2A', 2B'),     (A', B') in E x E,  E: y^2 = x^3 - n^2 x,
# where A' and B' are halves of the two D-axis marks (D = n after scaling) and h is the
# seventh cell divided by nothing (D = n):
#     rows {0,1}, cell (-1,j):  h(A, B) = 2 x(A) - x(B) + j n
#     rows {-1,1}, cell (0,j):  h(A, B) = (x(A) + x(B))/2 + j n
# A translate C = (A0', B0') + {(a Q', b Q')} (a, b coprime) lifts to the double cover
# y^2 = g(2Q') of C, g(Q) = h(A0 + aQ, B0 + bQ), A0 = 2A0', B0 = 2B0'. Since [2] is etale,
# its genus is 1 + 2r, r = number of geometric points where g has odd order (r = 0: two
# curves of genus 1).
#
# Modes:
#   bremner : (A0', B0') = (G1, G2), the Bremner-Sallows board (n = 154, rows {0,1}, j = -1)
#   origin  : (A0', B0') = (O, O): the curves on which the two marks satisfy b P_i = +-a P_j
#             (the two-mark relation curves), for every configuration with a D-axis pair
# Usage: sage directions.sage MODE MAXNORM
import sys
mode, maxnorm = sys.argv[1], Integer(sys.argv[2])
n = 154
E = EllipticCurve([-n^2, 0])
G1, G2 = E(-98, 1176), E(350, 5880)
assert set(E.gens()) == {G1, G2}
m, S, D = 425^2, -41496, 138600
assert (2*G1)[0] == m*n/D and (2*G2)[0] == (m + S)*n/D
K.<X> = FunctionField(QQ)
R.<Yv> = K[]
L.<Y> = K.extension(Yv^2 - (X^3 - n^2*X))
EL = E.base_extend(L)
Q = EL(X, Y)
if mode == "bremner":
    bases = {"bremner": (EL(2*G1), EL(2*G2))}
    hs = {"rows{0,1} j=-1": lambda xa, xb: 2*xa - xb - n}
else:
    bases = {"origin": (EL(0), EL(0))}
    hs = {f"rows{{0,1}} j={j}": (lambda xa, xb, j=j: 2*xa - xb + j*n) for j in (-1, 0, 1)}
    hs.update({f"rows{{-1,1}} j={j}": (lambda xa, xb, j=j: (xa + xb)/2 + j*n) for j in (-1, 0, 1)})
def odd_points(A0, B0, a, b, h):
    PA, PB = A0 + a*Q, B0 + b*Q
    if PA == EL(0) or PB == EL(0):
        return None
    g = h(PA[0], PB[0])
    if g == 0:
        return None
    return sum(p.degree() for p, e in g.divisor().list() if e % 2)
for name, (A0, B0) in bases.items():
    for a in range(0, isqrt(maxnorm) + 1):
        for b in range(-isqrt(maxnorm), isqrt(maxnorm) + 1):
            if a*a + b*b > maxnorm or gcd(a, b) != 1 or (a == 0 and b < 0):
                continue
            if mode == "origin" and (a == 0 or b == 0):
                continue                     # a coordinate identically O: boundary
            for hname, h in hs.items():
                r = odd_points(A0, B0, a, b, h)
                print(name, (a, b), hname, "odd points", r,
                      "lift genus", None if r is None else 1 + 2*r, flush=True)
