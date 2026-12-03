# Kummer structure of the hourglass six-set and the elliptic curves of the centre line (exotic track).
# Run:  nice -n 19 timeout 1800 sage exotic/scripts/kummer_hourglass.sage
# Everything is exact (rationals / number fields).

R.<s0, s1, s2> = QQ[]
# plane coordinates: the binary quadratic q(X,Y) = s0 X^2 - s1 X Y + s2 Y^2 with roots x1, x2
m = 2*s0 - s1 + 2*s2
S = 2*s0 - s1 - s2
D = -s0 + 2*s1 - s2
cell = {(i, j): m + i*S + j*D for i in (-1, 0, 1) for j in (-1, 0, 1)}
# Weierstrass parameter of each cell of the six-set T0 = {(+-1,0),(0,+-1),(1,1),(-1,-1)}
param = {(1, 1): oo, (1, 0): 2, (0, 1): -1, (-1, 0): 0, (0, -1): 1, (-1, -1): 1/2}
def qform(t):
    return s0 if t == oo else s0*t^2 - s1*t + s2
for c, t in param.items():
    ratio = cell[c] / qform(t)
    assert ratio.numerator().is_constant() and ratio.denominator().is_constant(), c
    print("cell", c, "=", ratio, "* q(t) with t =", t)
print("centre m =", m, "; (1,-1):", cell[(1, -1)], "; (-1,1):", cell[(-1, 1)])
# the dual conic: lines tangent to the conic of the six-set; discriminant of q
Delta = s1^2 - 4*s0*s2
mm, SS, DD = var('mm SS DD')
inv = matrix(QQ, [[2, -1, 2], [2, -1, -1], [-1, 2, -1]]).inverse()
sig = inv * vector([mm, SS, DD])
print("discriminant s1^2-4 s0 s2 in (m,S,D):", factor(sig[1]^2 - 4*sig[0]*sig[2]))

# genus-2 curve with Weierstrass points 0, 1, 2, -1, 1/2, oo
P.<x> = QQ[]
f = x*(x - 1)*(x - 2)*(x + 1)*(2*x - 1)
mu = lambda t: (t - 2)/(2*t - 1)
# mu permutes the six points: 0<->2, 1<->-1, oo<->1/2  (this is the centre line: pairs of antipodal cells)
for t in [0, 1, 2, -1]:
    print("mu(", t, ") =", mu(QQ(t)))
# lift of mu to y^2 = f(x):  f(mu(x)) = f(x) * r(x)^2
fm = f(mu(x))
rat = fm / f
print("f(mu(x))/f(x) =", factor(rat))
# centre-line bilinear form: x2 = mu(x1)  <=>  2 x1 x2 - x1 - x2 + 2 = 0, i.e. m with s0=1, s1=x1+x2, s2=x1 x2
X1, X2 = var('X1 X2')
print("m(x1,x2) =", expand(m.subs(s0=1, s1=X1 + X2, s2=X1*X2)))

# elliptic quotients by the two lifts of mu: invariants u = x + mu(x), and y-twisted invariants
H = HyperellipticCurve(f)
print("Igusa-Clebsch invariants of C:", H.igusa_clebsch_invariants())
# Generic method: C has the extra involution, so C is isomorphic to y^2 = g(z^2); find z with mu(z) = -z
# fixed points of mu: x^2 - x + 1 = 0 -> primitive 6th roots of unity; over Q(sqrt(-3)) conjugate mu to z -> -z
K.<w> = QuadraticField(-3)
zeta = (1 + w)/2   # primitive 6th root of unity, a fixed point of mu
zb = (1 - w)/2
assert mu(zeta) == zeta and mu(zb) == zb
PK.<X> = K[]
# Moebius map z = (x - zeta)/(x - zb) sends fixed points to 0, oo, so mu becomes z -> -z
zval = {t: ((t - zeta)/(t - zb) if t != oo else K(1)) for t in [0, 1, 2, -1, 1/2, oo]}
print("images of the Weierstrass points under z:", zval)
sq = {t: zval[t]^2 for t in zval}
print("their squares (three values, each twice):", sq)
vals = sorted(set(sq.values()), key=str)
print("distinct squares:", vals)
# then C ~ y^2 = prod (z^2 - a_k), a_k = vals; E1: v^2 = prod(u - a_k), E2: v^2 = u * prod(u - a_k)
g = prod(X - a for a in vals)
E1 = EllipticCurve(K, [0, g[2], 0, g[1], g[0]])  # v^2 = u^3 + ... (g monic cubic)
g2 = X*g
# E2: v^2 = u*(u-a1)(u-a2)(u-a3) is quartic with a rational root u=0: send u -> 1/u
E2q = HyperellipticCurve(g2)
print("j(E1) =", E1.j_invariant())
gg = prod(1 - a*X for a in vals)   # u^4 * g(1/u)/u = prod(1 - a u)  -> cubic
E2 = EllipticCurve(K, [0, gg[2]/gg[3]*1, 0, gg[1]/gg[3], gg[0]/gg[3]]) if gg[3] != 0 else None
print("j(E2) =", E2.j_invariant() if E2 else None)
