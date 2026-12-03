# Two-mark relation curves on the seven-square surfaces (REPORT.md, item 2 and section 4).
#
# For a configuration with a D-axis pair (rows {0,1} plus cell (-1,j), or rows {-1,1} plus
# cell (0,j)) the boards on which the two marks satisfy b*P_i = +-a*P_j (a, b coprime) lie on
# the image in X_7 of the sigma-invariant curves {(T1 + aQ', T2 + bQ')} of W. With u = x(Q')
# (normalised D = 1, E: y^2 = x^3 - x) that image is the hyperelliptic curve
#       t^2 = u (u^2 - 1) * g(u),   g(u) = h(x([2a]Q'), x([2b]Q')),
#   h = 2X_A - X_B + j (rows {0,1})   or   (X_A + X_B)/2 + j (rows {-1,1}),
# because the seventh cell must be a square times a row cell, and a row cell x([2k]Q') is
# a square divided by u(u^2 - 1). Its geometric genus is (number of odd places - 2)/2.
# Usage: sage relation_curves.sage MAXNORM
import sys
maxnorm = Integer(sys.argv[1])
E = EllipticCurve([-1, 0])
R.<u> = QQ[]
F = R.fraction_field()
xm = {}
def xmul(k):
    if k not in xm:
        xm[k] = F(E.multiplication_by_m(k, x_only=True)(u)) if k != 0 else None
    return xm[k]
def odd_places(f):
    f = F(f)
    num, den = f.numerator(), f.denominator()
    cnt = 0
    for g, e in num.factor():
        if e % 2:
            cnt += g.degree()
    for g, e in den.factor():
        if e % 2:
            cnt += g.degree()
    if (num.degree() - den.degree()) % 2:   # odd order at infinity
        cnt += 1
    return cnt
configs = [(f"rows{{0,1}} + cell (-1,{j})", lambda XA, XB, j=j: 2*XA - XB + j) for j in (-1, 0, 1)] + \
          [(f"rows{{-1,1}} + cell (0,{j})", lambda XA, XB, j=j: (XA + XB)/2 + j) for j in (-1, 0, 1)]
for a in range(1, isqrt(maxnorm) + 1):
    for b in range(1, isqrt(maxnorm) + 1):
        if a*a + b*b > maxnorm or gcd(a, b) != 1 or (a == 1 and b == 1):
            continue
        out = []
        for name, h in configs:
            g = h(xmul(2*a), xmul(2*b))
            r = odd_places(u*(u^2 - 1)*g)
            out.append((name, (r - 2)//2))
        print(f"relation {b}*P_i = +-{a}*P_j:", "; ".join(f"{nm}: genus {gg}" for nm, gg in out), flush=True)
