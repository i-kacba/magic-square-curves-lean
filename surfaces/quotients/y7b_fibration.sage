# The elliptic fibration of the degree-four seven-line K3 quotient Y of 7b in the
# normal form (PART2.md, section 3.3), its Mordell-Weil group, and the lift test.
#
# Normal form (case 1): X_7b = {P, Q, 2-P, 2Q-1, P(Q-1)+1, 2(P-1)(Q-1)+1 squares}.
# Y = {r^2 = p^2 q^2 + 1 - p^2,  s^2 = 2(p^2-1) q^2 + 3 - 2p^2}  (P = p^2, Q = q^2),
# X_7b = Y(sqrt(2 - p^2), sqrt(2 q^2 - 1)).  The fibration Y -> P^1_p has fibres
# D_p: r^2 = a T + b, s^2 = c T + d, q^2 = T with a = p^2, b = 1 - p^2,
# c = 2(p^2 - 1), d = 3 - 2p^2; D_p -> E_p : y^2 = T (aT + b)(cT + d),
# (q, r, s) -> (q^2, q r s), and every K-point S of E (K = Q(p)) gives the section
# q = sqrt(T(2S)) of D (T(2S) is a square in K because E has full 2-torsion).
# A section sigma: p -> q(p) lifts to X_7b with branch number
#     b = #odd points of (2 - p^2) and (2 q(p)^2 - 1) on P^1_p        (Lemma 6),
# and over Q it needs 2 - p^2 and 2 q^2 - 1 to be squares at the point.
#
# Run: sage y7b_fibration.sage [coefficient bound for the point search, default 3]
import sys, itertools

BOUND = int(sys.argv[1]) if len(sys.argv) > 1 else 3
R.<p> = QQ[]
K = R.fraction_field()
a, b, c, d = p**2, 1 - p**2, 2 * (p**2 - 1), 3 - 2 * p**2
# monic model: x = a c T, Y = a^2 c^2 y:  Y^2 = x (x + b c)(x + a d)
A2, A4 = b * c + a * d, (b * c) * (a * d)
E = EllipticCurve(K, [0, A2, 0, A4, 0])
print("E:", E.a_invariants())
print("discriminant:", factor(E.discriminant().numerator()), "/", factor(E.discriminant().denominator()))

def T_of(x):    # T = x / (a c)
    return x / (a * c)

# 2-torsion and 4-torsion
roots = [K(0), -b * c, -a * d]
tors2 = [E(0)] + [E(r, 0) for r in roots]
print("2-torsion x:", roots)
four = []
for r in roots:
    others = [rr for rr in roots if rr != r]
    # (r, 0) in 2E(K) iff r - e is a square in K for all roots e (r - r = 0 handled by the product rule)
    vals = [r - e for e in others]
    prodv = vals[0] * vals[1]
    sq = [K(v).numerator().is_square() and K(v).denominator().is_square() for v in vals]
    print(f"   halving ({r}, 0): differences {[factor(v) for v in vals]}")

# point search: x a polynomial in p of degree <= 4 with |coefficients| <= BOUND
found = []
rhs_f = lambda x: x * (x + A2) * x + A4 * x  # placeholder, not used
def is_sq_poly(f):
    f = R(f)
    if f == 0: return True
    c0 = f.leading_coefficient()
    return c0.is_square() and (f / c0).is_square()
seen = set()
for coeffs in itertools.product(range(-BOUND, BOUND + 1), repeat=5):
    x = R(list(coeffs))
    val = x**3 + R(A2) * x**2 + R(A4) * x
    if val == 0:
        continue
    if is_sq_poly(val):
        y = sqrt(val) if False else None
        fval = val
        cc = fval.leading_coefficient()
        yy = cc.sqrt() * (fval / cc).sqrt()
        Pt = E(K(x), K(yy))
        key = tuple(coeffs)
        if key in seen: continue
        seen.add(key)
        found.append(Pt)
print(f"points with polynomial x of degree <= 4, |coeff| <= {BOUND}: {len(found)}")
for Pt in found:
    print("   x =", factor(Pt[0]) if Pt[0] != 0 else 0)

# specialisation ranks (upper bound for the rank over Q(p) at generic p0)
print("specialisation ranks:")
for p0 in [QQ(3), QQ(5), QQ(7) / 2, QQ(7), QQ(11) / 3, QQ(13) / 4]:
    E0 = EllipticCurve(QQ, [0, A2(p0), 0, A4(p0), 0])
    rk = pari(E0.minimal_model()).ellrank()
    print(f"   p0 = {p0}: rank bounds {rk[0]}..{rk[1]}")

# Bremner's point: p0 = 289/205, q0 = 373/527
p0, q0 = QQ(289) / 205, QQ(373) / 527
T0 = q0**2
Eb = EllipticCurve(QQ, [0, A2(p0), 0, A4(p0), 0])
x0 = (a * c)(p0) * T0
y0sq = x0**3 + A2(p0) * x0**2 + A4(p0) * x0
print("Bremner: x0 =", x0, " y0^2 square:", y0sq.is_square())
if y0sq.is_square():
    R0 = Eb(x0, y0sq.sqrt())
    rkb = pari(Eb.minimal_model()).ellrank()
    print(f"   fibre at p0 = 289/205: rank bounds {rkb[0]}..{rkb[1]}, torsion {Eb.torsion_order()}, "
          f"R0 {'torsion' if R0.has_finite_order() else 'of infinite order'}")

# Sections of D_p.  The section q = r = s = 1 (the degenerate line D = 0) maps to
# R1 = (x, Y) = (a c, a c) in the monic model (T = 1); D(K) maps onto the coset
# R1 + 2E(K), so every section of D is q = sqrt(T(R)) with R = R1 + 2S, S in E(K).
R1 = E(K(a * c), K(a * c))
print("R1 =", R1, " (infinite order: its specialisation at p0 = 289/205 has positive height, bremner_normal_form.py; PART2.md 3.4)")

def cells_PQ(P_, Q_):
    """The nine cells of 7b (case 1 scaling) as functions of P, Q."""
    m_ = P_ * Q_ - P_ + 1
    mpS = Q_ * (2 - P_)
    mpD = 2 * (P_ - 1) * (Q_ - 1) + 1
    D_ = mpD - m_
    S_ = mpS - m_
    return {(i, j): m_ + i * S_ + j * D_ for i in (-1, 0, 1) for j in (-1, 0, 1)}

def lift_report(R, label):
    if R == E(0):
        return
    T2 = K(T_of(R[0]))
    num, den = T2.numerator(), T2.denominator()
    if not (is_sq_poly(num) and is_sq_poly(den)):
        print(f"   {label}: T(R) not a square in Q(p) (wrong coset?)"); return
    q = K(num.leading_coefficient().sqrt() * (num / num.leading_coefficient()).sqrt()) / \
        K(den.leading_coefficient().sqrt() * (den / den.leading_coefficient()).sqrt())
    cl = cells_PQ(K(p**2), T2)
    degen = any(v == 0 for v in cl.values()) or any(cl[x_] == cl[y_] for x_ in cl for y_ in cl if x_ < y_)
    g = 2 * T2 - 1
    gn, gd = g.numerator(), g.denominator()
    odd = R(1) if False else Rp(1)
    for part in (gn, gd):
        for f, e in part.factor():
            if e % 2: odd *= f
    extra = odd.degree() - (2 if odd % (p**2 - 2) == 0 else 0)
    infodd = (gd.degree() - gn.degree()) % 2
    bnum = 2 + extra + infodd
    const = ZZ(gn.leading_coefficient().numerator() * gn.leading_coefficient().denominator() *
               gd.leading_coefficient().numerator() * gd.leading_coefficient().denominator()).squarefree_part()
    print(f"   {label}: q = {factor(q) if q != 0 else 0}; degenerate: {degen}; 2q^2-1 odd part degree {odd.degree()}, "
          f"odd at infinity {bool(infodd)}, leading class {const}; b = {bnum}")

Rp = R
# Z0: the section with T = 1/2 (where 2q^2 - 1 vanishes): x = a c / 2 = p^2 (p^2 - 1)
Z0 = E(K(p**2 * (p**2 - 1)), K(p**2 * (p**2 - 1) * (2 - p**2)))
print("Z0 = (p^2(p^2-1), p^2(p^2-1)(2-p^2)) is on E; R1 + Z0 =", R1 + Z0, "(2-torsion, so Z0 = -R1 + T2)")
gens_extra = [Z0]
gens = [R1] + [S_ for S_ in found if S_[0] not in (R1[0], Z0[0])][:1]   # Z0 = -R1 + T2 adds nothing
print(f"lift test on sections R1 + 2S, S = n0 R1 + n1 G1 + ... + torsion, |n| <= 2 (generators: {len(gens)}):")
seenR = set()
for ns in itertools.product(range(-2, 3), repeat=len(gens)):
    for j, Tt in enumerate(tors2):
        S_ = sum((n * g for n, g in zip(ns, gens)), E(0)) + Tt
        Rr = R1 + 2 * S_
        if Rr == E(0):
            continue
        key = str(Rr[0])
        if key in seenR:
            continue
        seenR.add(key)
        lift_report(Rr, f"S = {ns} + T{j}")
