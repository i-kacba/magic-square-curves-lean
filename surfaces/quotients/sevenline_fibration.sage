# Elliptic fibrations of the seven-line K3 quotients of degree 4 of the
# seven-square surface 7b (Bremner's configuration, Bremner's coordinates):
# PART2.md, section 3.
#
# For a seven-line K3 quotient Y = Y_W (r = 4) with Q4 points P1, P2 on the cell
# line M: a1, a2 are the other lines through P1, b1, b2 those through P2, c1, c2
# the remaining two.  Coordinates: u on the pencil at P1 (l1(u) = a1 + u a2),
# v on the pencil at P2 (l2(v) = b1 + v b2); the point (u, v) is l1(u) x l2(v)
# and every cell is the bilinear form det(c, l1(u), l2(v)).
# The fibration phi_u (lines through P1) of the K3 model has base the conic
# w^2 = -u (the character {a1, a2} lies in W) and fibres the (Z/2)^3-covers of
# P^1_v branched at v(b1), v(b2), v(c1 on the line), v(c2 on the line); its
# Jacobian is isogenous to the Jacobian of the quotient double cover
#      y^2 = l_b1 l_b2 l_c1 l_c2  (restricted to the line),
# which is what we write in Weierstrass form over Q(w).  We print the singular
# fibres (Kodaira types from c4, c6, Delta, after local minimisation), the
# Euler number (24 for a K3), the sum of (m_v - 1), the torsion visible in the
# full 2-torsion, the special fibre over u = u_M (branch locus of X_A -> Y), and
# Bremner's point: its fibre, the rank of that fibre over Q and whether the
# point is torsion on it.
import itertools

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
def vec(c): return vector(QQ, [1, c[0], c[1]])
def name(c):
    s = 'm'
    if c[0]: s += '+S' if c[0] > 0 else '-S'
    if c[1]: s += '+D' if c[1] > 0 else '-D'
    return s
PBr = vector(QQ, [180625, -41496, 138600])

# the five degree-4 seven-line K3 quotients of 7b (sevenline_k3_7b.txt): (P1 lines, P2 lines, M)
CASES = [
    ([(-1, -1), (0, -1), (1, -1)], [(1, -1), (1, 0), (1, 1)], (1, -1)),
    ([(-1, -1), (0, 0), (1, 1)], [(0, -1), (0, 0), (0, 1)], (0, 0)),
    ([(-1, -1), (0, -1), (1, -1)], [(0, -1), (0, 0), (0, 1)], (0, -1)),
    ([(-1, -1), (0, -1), (1, -1)], [(-1, -1), (0, 0), (1, 1)], (-1, -1)),
    ([(-1, -1), (0, 0), (1, 1)], [(1, -1), (1, 0), (1, 1)], (1, 1)),
]
A_Br = [c for c in CELLS if c not in [(-1, 0), (-1, 1)]]

Rw.<w> = QQ[]
Fw = Rw.fraction_field()

def kodaira(vc4, vc6, vD):
    if vD == 0: return ('I0', 0)
    if vc4 == 0: return ('I%d' % vD, vD - 1)
    if vD == 2: return ('II', 0)
    if vD == 3: return ('III', 1)
    if vD == 4: return ('IV', 2)
    if vD == 6: return ('I0*', 4)
    if vD > 6 and vc4 == 2: return ('I%d*' % (vD - 6), vD - 6 + 4)
    if vD == 8: return ('IV*', 6)
    if vD == 9: return ('III*', 7)
    if vD == 10: return ('II*', 8)
    return ('?', 0)

def fibre_types(EE, weights=(8, 12, 24)):
    c4, c6, Dl = EE.c4(), EE.c6(), EE.discriminant()
    places = set()
    for f in (c4, c6, Dl):
        if f == 0: continue
        for g in (Fw(f).numerator(), Fw(f).denominator()):
            for p, _ in g.factor():
                places.add(p)
    def val(f, p):
        f = Fw(f)
        if f == 0: return 99
        if p == 'inf': return f.denominator().degree() - f.numerator().degree()
        return f.numerator().valuation(p) - f.denominator().valuation(p)
    out, e, corr = [], 0, 0
    for p in list(places) + ['inf']:
        vc4, vc6, vD = val(c4, p), val(c6, p), val(Dl, p)
        if p == 'inf':
            vc4, vc6, vD = vc4 + weights[0], vc6 + weights[1], vD + weights[2]
        while vc4 >= 4 and vc6 >= 6 and vD >= 12:
            vc4, vc6, vD = vc4 - 4, vc6 - 6, vD - 12
        while vD < 0 or vc4 < 0 or vc6 < 0:
            vc4, vc6, vD = vc4 + 4, vc6 + 6, vD + 12
        typ, contrib = kodaira(min(vc4, 99), min(vc6, 99), vD)
        if typ != 'I0':
            d = 1 if p == 'inf' else p.degree()
            out.append((typ, d, str(p)))
            e += d * vD
            corr += d * contrib
    return out, e, corr

for idx, (L1, L2, Mc) in enumerate(CASES):
    a = [c for c in L1 if c != Mc]
    b = [c for c in L2 if c != Mc]
    cc = [c for c in A_Br if c not in L1 and c not in L2]
    print('=' * 78)
    print(f"case {idx + 1}: M = {name(Mc)}, P1-lines {[name(x) for x in a]}, P2-lines {[name(x) for x in b]}, others {[name(x) for x in cc]}")
    S.<u, v> = QQ[]
    l1 = vec(a[0]) + u * vec(a[1])
    l2 = vec(b[0]) + v * vec(b[1])
    pt = l1.cross_product(l2)
    cell = {c: vec(c) * pt for c in CELLS}
    # u_M, v_M
    uM = [r for r in QQ['z'](list((vec(Mc).cross_product(vec(a[0]) + QQ['z'].gen() * vec(a[1]))))[0]).roots()] if False else None
    # u_M: l1(u_M) proportional to M
    z = polygen(QQ)
    mat = matrix(QQ['z'], [vec(a[0]) + z * vec(a[1]), vec(Mc)])
    uM = gcd([m for m in mat.minors(2) if m != 0]).roots()[0][0]
    mat = matrix(QQ['z'], [vec(b[0]) + z * vec(b[1]), vec(Mc)])
    vM = gcd([m for m in mat.minors(2) if m != 0]).roots()[0][0]
    print(f"   u_M = {uM}, v_M = {vM}")
    # check {a1,a2}: l_a1 l_a2 = -u * (square in v)
    q = cell[a[0]] * cell[a[1]]
    # the double cover y^2 = l_b1 l_b2 l_c1 l_c2 on the line l1(u): l_b2 is constant in v
    # (b2 sits at v = infinity), l_b1 = v * (...), so f is a cubic in v with the root v = 0
    f = cell[b[0]] * cell[b[1]] * cell[cc[0]] * cell[cc[1]]
    fv = f.polynomial(v)
    assert fv.degree() == 3 and fv(0) == 0
    cf = [Fw(fv[k].subs(u=-w**2)) if fv[k] in S else Fw(QQ(fv[k])) for k in range(4)]
    c0, c1, c2, c3 = cf
    # X = c3 v, Y = c3 y:  Y^2 = X^3 + c2 X^2 + c1 c3 X + c0 c3^2
    EE = EllipticCurve(Fw, [0, c2, 0, c1 * c3, c0 * c3**2])
    fib, e, corr = fibre_types(EE)
    print(f"   Jacobian (up to isogeny) over Q(w), u = -w^2: {EE.a_invariants()}")
    print(f"   singular fibres: {fib}")
    print(f"   Euler number {e}; sum(m_v - 1) = {corr}; Shioda-Tate: MW rank = rho - 2 - {corr} <= {20 - 2 - corr}")
    # Bremner's point
    # u0: l1(u0) passes through PBr: (a0 + u a1) . PBr = 0
    u0 = -(vec(a[0]) * PBr) / (vec(a[1]) * PBr)
    v0 = -(vec(b[0]) * PBr) / (vec(b[1]) * PBr)
    w0sq = -u0
    print(f"   Bremner: u0 = {u0}, v0 = {v0}, -u0 square: {w0sq.is_square()}")
    if w0sq.is_square():
        w0 = w0sq.sqrt()
        ev = lambda g: Fw(g)(w0)
        E0 = EllipticCurve(QQ, [ev(x_) for x_ in EE.a_invariants()])
        fval = f.subs(u=u0, v=v0)
        print(f"      cubic value at Bremner's point: square: {QQ(fval).is_square()}")
        if QQ(fval).is_square():
            Pt = E0(ev(c3) * v0, ev(c3) * QQ(fval).sqrt())
            Em = E0.minimal_model()
            rk = pari(Em).ellrank()
            print(f"      fibre through Bremner: conductor {Em.conductor().factor()}, rank bounds {rk[0]}..{rk[1]}, "
                  f"torsion {E0.torsion_order()}, Bremner's point {'TORSION' if Pt.has_finite_order() else 'of infinite order'}")
