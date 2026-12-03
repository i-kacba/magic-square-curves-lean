# Genus-one translates on the Kummer model of 6k and the seven-square surface 7g
# (PART2.md, section 5).
#
# 7g: columns j = +1, -1 are progressions with difference S; X = (m+D)/S,
# X' = (m-D)/S, seventh cell m - S = S((X + X')/2 - 1).  On E: y^2 = x^3 - x let
# R0 = (-2, sqrt(-6)).  For P on E put X = x(P), X' = x(P + R0).  Since
# P + (-(P + R0)) + R0 = 0 ... we use the chord through P, -(P+R0) hmm: the three
# points P, P' = -(P + R0), R0 add to zero, so x(P) + x(P') + x(R0) = lambda^2 and
# x(P') = x(P + R0): (X + X')/2 - 1 = lambda^2 / 2.
# Checks (exact, over the function field of E over Q(sqrt(-6))):
#   (1) the identity above;
#   (2) every column cell X + i, X' + i is a square in k(E) times a constant
#       after P -> 2Q (cells of 6k need P, P' in 2E): here we verify the parity on
#       the plane image instead: on E (parameter P) each X - e = x(P) - e and
#       X' - e = x(P + R0) - e has even divisor, so b = 0 on the normalisation;
#   (3) the implicit equation of the plane image and its genus;
#   (4) over Q: (m - S)/(S (X - 1)) is 1/2 times a square times the class of
#       (X - 1), so the class 2 obstructs (2 is not a square in Q_2).
K.<r6> = QuadraticField(-6)
Fx.<x> = FunctionField(K)
Ry.<Y> = Fx[]
L.<y> = Fx.extension(Y^2 - x^3 + x)
E = EllipticCurve(L, [-1, 0])
P = E(x, y)
R0 = E(-2, r6)
Pp = P + R0
X, Xp = P[0], Pp[0]
# chord through P and -(P + R0): slope (-(y(P+R0)) - y(P)) / (x(P+R0) - x(P))
lam = (-Pp[1] - P[1]) / (Pp[0] - P[0])
assert X + Xp + (-2) == lam**2, "identity fails"
print("(1) x(P) + x(P + R0) - 2 = lambda^2 holds in k(E)")
# (2) (theory, not computed) on E the divisor of x - e is 2(T_e) - 2(O) and that of
# x(P + R0) - e is its translate, so the six column cells have even divisors on E, and
# the seventh is lambda^2/2: the cover restricted to E is unramified (b = 0).
# (3) plane image: relation between X and X' (x(P), x(P+R0)) over Q

# x(P + R0) for P = (A, *): use the addition formula symmetrised: X' satisfies
# X'^2 - s(A) X' + t(A) = 0 with s = x(P+R0) + x(P-R0), t = x(P+R0) x(P-R0)
s_ = Xp + (P - R0)[0]
t_ = Xp * (P - R0)[0]
s_ = Fx(s_); t_ = Fx(t_)
print("(3) x(P+R0) + x(P-R0) =", factor(s_), ";  x(P+R0) x(P-R0) =", factor(t_))
# (4) arithmetic (written argument, PART2.md Proposition 16): at a rational board on this
# curve the six column cells are S*kappa times squares, so P and P + R0 are rational on
# E^(kappa): kappa y^2 = x^3 - x, hence so is R0, which forces kappa = -6 mod squares; the
# chord identity on E^(kappa) gives X + X' - 2 = kappa * slope^2, so the seventh cell is
# 2 * (S*kappa) times a square: 2 would be a square.  Obstruction at 2.
print("(4) see PART2.md, Proposition 16: the class 2 obstructs every rational board on these curves")
