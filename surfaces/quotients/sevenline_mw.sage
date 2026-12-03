# Mordell-Weil groups of the pencils at P1 on the five degree-four seven-line K3
# quotients of 7b (Bremner's coordinates), points from special lines, the lift
# test for sections, and Bremner's point.  PART3.md, section 1.
#
# For a case (P1-lines a1, a2, M; P2-lines b1, b2, M; others c1, c2):
#  * cells are the bilinear forms det(c, l1(u), l2(v)), l1 = a1 + u a2, l2 = b1 + v b2;
#  * the characters {a1, a2} and {b1, b2} of W say kappa_a u = w^2 and kappa_b v = T = q^2;
#  * two further characters T1 (containing c1 but not c2) and T2 (c2 not c1) give,
#    after these substitutions, r^2 = A1 T + B1 and s^2 = A2 T + B2 over K = Q(w):
#    the fibre D of Y over the base w; its Jacobian is E: y^2 = T(A1 T + B1)(A2 T + B2);
#  * remaining square roots: g1 = l_M/l_a1 (a function of w) and g2 = l_M/l_b1
#    (a function of T); a section R of D (q^2 = T(R)) lifts to X_7b with branch
#    number b = #odd points of g1 on the base + #odd points of g2(T(R)) (Lemma 6),
#    counted on P^1_w with coincidences merged.
# Points of E: every line L of the plane not through P1 gives T_L(w); L gives a
# point of E over Q(sqrt c) if T_L (A1 T_L + B1)(A2 T_L + B2) is c times a square.
# Candidate lines: all lines through two crossing points of the nine-line
# arrangement (they include the eight coincidence lines).
#
# Run:  sage sevenline_mw.sage CASE   (CASE = 1..5)
import sys, itertools

CASE = int(sys.argv[1]) if len(sys.argv) > 1 else 1
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
def vec(c): return vector(QQ, [1, c[0], c[1]])
def name(c):
    s = 'm'
    if c[0]: s += '+S' if c[0] > 0 else '-S'
    if c[1]: s += '+D' if c[1] > 0 else '-D'
    return s
A_BR = [c for c in CELLS if c not in [(-1, 0), (-1, 1)]]
PBR = vector(QQ, [180625, -41496, 138600])
CASES = {
    1: ([(-1, -1), (0, -1), (1, -1)], [(1, -1), (1, 0), (1, 1)], (1, -1)),
    2: ([(-1, -1), (0, 0), (1, 1)], [(0, -1), (0, 0), (0, 1)], (0, 0)),
    3: ([(-1, -1), (0, -1), (1, -1)], [(0, -1), (0, 0), (0, 1)], (0, -1)),
    4: ([(-1, -1), (0, -1), (1, -1)], [(-1, -1), (0, 0), (1, 1)], (-1, -1)),
    5: ([(-1, -1), (0, 0), (1, 1)], [(1, -1), (1, 0), (1, 1)], (1, 1)),
}
RHO = {1: ('6h', 19), 2: ('6e', 18), 3: ('6f', 19), 4: ('6d', 20), 5: ('6g', 18)}

L1, L2, Mc = CASES[CASE]
a = [c for c in L1 if c != Mc]; b = [c for c in L2 if c != Mc]
cc = [c for c in A_BR if c not in L1 and c not in L2]
print(f"case {CASE}: M = {name(Mc)}, a = {[name(x) for x in a]}, b = {[name(x) for x in b]}, c = {[name(x) for x in cc]}")

# character group W: all even T with |T & L| even for both Q4 triples (it is the W of
# sevenline_k3_7b.txt: the characters even on {M, a1, a2} and on {M, b1, b2})
def W_elements():
    out = []
    for r in range(0, 8):
        for T in itertools.combinations(A_BR, r):
            T = set(T)
            if len(T) % 2: continue
            if len(T & set(L1)) % 2 or len(T & set(L2)) % 2: continue
            out.append(frozenset(T))
    return out
Wel = W_elements()
assert len(Wel) == 16, len(Wel)

S.<u, v> = QQ[]
l1 = vec(a[0]) + u * vec(a[1]); l2 = vec(b[0]) + v * vec(b[1])
pt = l1.cross_product(l2)
cell = {c: vec(c) * pt for c in A_BR}
def fT(T): return prod([cell[c] for c in T])

def sqclass_const(f):
    """f = const * square in Q[u,v]? return the squarefree const, else None."""
    F = f.factor()
    if any(e % 2 for _, e in F): return None
    return ZZ(QQ(F.unit()).numerator() * QQ(F.unit()).denominator()).squarefree_part()

# kappa_a: f_{a1 a2} = (const) * u * square
fa = fT({a[0], a[1]}); fb = fT({b[0], b[1]})
ka = sqclass_const(S(fa / u)); kb = sqclass_const(S(fb / v))
assert ka is not None and kb is not None
print(f"   kappa_a u = w^2 with kappa_a = {ka};  kappa_b v = T = q^2 with kappa_b = {kb}")
R2.<w, T> = QQ[]
F2 = R2.fraction_field()
def sub(f):
    return F2(f(u=F2(w**2 / ka), v=F2(T / kb)))

def odd_part_wT(f):
    """odd part of f in Q(w,T)^*/squares, T treated as a square; returns (const class, product)."""
    f = F2(f)
    num, den = f.numerator(), f.denominator()
    const = QQ(1); res = R2(1)
    for part, sg in ((num, 1), (den, -1)):
        Fa = part.factor()
        const *= QQ(Fa.unit())**sg
        for g, e in Fa:
            if e % 2 and g != T:
                res *= g
    return ZZ(const.numerator() * const.denominator()).squarefree_part(), res

T1 = next(X for X in Wel if cc[0] in X and cc[1] not in X)
T2 = next(X for X in Wel if cc[1] in X and cc[0] not in X)
k1, g1T = odd_part_wT(sub(fT(T1))); k2, g2T = odd_part_wT(sub(fT(T2)))
print(f"   r^2 = {k1} * ({g1T}),  s^2 = {k2} * ({g2T})")
# write k_i g_i = A_i T + B_i (A_i, B_i in Q[w])
def lin_T(k, g):
    P = (k * g).polynomial(T)
    assert P.degree() == 1, P
    return P[1], P[0]
A1, B1 = lin_T(k1, g1T); A2, B2 = lin_T(k2, g2T)
Rw.<x> = QQ[]
Kw = FractionField(QQ['w'])
wv = Kw.gen()
A1K, B1K, A2K, B2K = [Kw(QQ['w'](R2(f).univariate_polynomial())) if R2(f) != 0 else Kw(0) for f in (A1, B1, A2, B2)]
# monic model x = A1 A2 T, Y^2 = x (x + B1 A2)(x + A1 B2)
E = EllipticCurve(Kw, [0, B1K * A2K + A1K * B2K, 0, (B1K * A2K) * (A1K * B2K), 0])
print("   E:", E.a_invariants())
print(f"   rho(Y) = rho({RHO[CASE][0]}) = {RHO[CASE][1]} (transcendental part of Y = that of the six-square K3 on A minus M)")
x_of_T = lambda Tv: A1K * A2K * Tv

# remaining functions
gM1 = sub(cell[Mc] / cell[a[0]]); gM2 = sub(cell[Mc] / cell[b[0]])
print(f"   g1 = l_M/l_a1 = {factor(gM1)};   g2 = l_M/l_b1 = {factor(gM2)}")

# ---------------- candidate lines through two crossing points
def crossings():
    pts = set()
    for c1_, c2_ in itertools.combinations(CELLS, 2):
        p = vec(c1_).cross_product(vec(c2_))
        g = gcd(list(p)); p = p / g
        for t_ in p:
            if t_ != 0:
                if t_ < 0: p = -p
                break
        pts.add(tuple(p))
    return [vector(QQ, p) for p in pts]
CR = crossings()
lines = set()
for p1_, p2_ in itertools.combinations(CR, 2):
    Lv = p1_.cross_product(p2_)
    if Lv == 0: continue
    g = gcd(list(Lv)); Lv = Lv / g
    for t_ in Lv:
        if t_ != 0:
            if t_ < 0: Lv = -Lv
            break
    lines.add(tuple(Lv))
P1pt = vec(a[0]).cross_product(vec(a[1])); P2pt = vec(b[0]).cross_product(vec(b[1]))
cell_lines = {tuple(vec(c)) for c in CELLS}
print(f"   {len(lines)} lines through two crossing points ({len(cell_lines)} of them cell lines)")

def T_on_line(Lv):
    """T as a function of w along the line L (not through P1): the point of L on l1(u)."""
    Lv = vector(QQ, Lv)
    # point on L and on l1(u): intersection; then v from l2(v) through it
    Su.<uu> = QQ[]
    l1u = vec(a[0]) + uu * vec(a[1])
    ptL = l1u.cross_product(Lv)      # point(u)
    # v: l2(v) . ptL = 0 -> (b1 + v b2).ptL = 0
    vnum = -(vec(b[0]) * ptL); vden = vec(b[1]) * ptL
    if vden == 0: return None
    vu = FractionField(Su)(vnum / vden)
    Tw = kb * vu(uu=wv**2 / ka)
    return Kw(Tw)

points = []
for Lv in sorted(lines):
    Lvec = vector(QQ, Lv)
    if Lvec * P1pt == 0:  # through P1: a fibre
        continue
    Tw = T_on_line(Lv)
    if Tw is None or Tw == 0: continue
    xw = x_of_T(Tw)
    rhs = xw**3 + E.a2() * xw**2 + E.a4() * xw
    if rhs == 0:
        continue
    num, den = rhs.numerator(), rhs.denominator()
    ok = all(e % 2 == 0 for _, e in num.factor()) and all(e % 2 == 0 for _, e in den.factor())
    if not ok: continue
    c0 = QQ(num.leading_coefficient() / den.leading_coefficient())
    cls = ZZ(c0.numerator() * c0.denominator()).squarefree_part()
    kind = 'cell line' if Lv in cell_lines else 'line'
    Tsq = all(e % 2 == 0 for _, e in Tw.numerator().factor()) and all(e % 2 == 0 for _, e in Tw.denominator().factor())
    points.append((Lv, xw, cls, Tsq))
    print(f"   point from {kind} {Lv}: x = {factor(xw) if xw != 0 else 0}, y over Q(sqrt({cls})), T square (section of D): {Tsq}")

# ---------------- heights at a specialisation, independence, Bremner
u0 = -(vec(a[0]) * PBR) / (vec(a[1]) * PBR); v0 = -(vec(b[0]) * PBR) / (vec(b[1]) * PBR)
w0sq = ka * u0
print(f"   Bremner: u0 = {u0}, v0 = {v0}, w0^2 = {w0sq} (square: {w0sq.is_square()}), T0 = {kb * v0} (square: {(kb * v0).is_square()})")
w0 = w0sq.sqrt()
def ev(f, t0):
    f = Kw(f)
    return QQ(f.numerator()(t0) / f.denominator()(t0))
E0 = EllipticCurve(QQ, [0, ev(E.a2(), w0), 0, ev(E.a4(), w0), 0])
print("   fibre at Bremner: rank bounds", pari(E0.minimal_model()).ellrank()[:2], " torsion", E0.torsion_order())
x0 = QQ(x_of_T(kb * v0).numerator()(w0) / x_of_T(kb * v0).denominator()(w0))
y0sq = x0**3 + E0.a2() * x0**2 + E0.a4() * x0
assert y0sq.is_square()
R0 = E0(x0, y0sq.sqrt())
rat = [(Lv, xw) for (Lv, xw, cls, Tsq) in points if cls == 1]
spec = []
for Lv, xw in rat:
    xv = QQ(xw.numerator()(w0) / xw.denominator()(w0)) if xw.denominator()(w0) != 0 else None
    if xv is None: continue
    ysq = xv**3 + E0.a2() * xv**2 + E0.a4() * xv
    if ysq.is_square() and ysq != 0:
        spec.append((Lv, E0(xv, ysq.sqrt())))
if spec:
    Ps = [P for _, P in spec]
    def numrank(H, tol=1e-20):
        M = matrix(RealField(200), H)
        ev_ = sorted(abs(t_) for t_ in M.change_ring(RDF).eigenvalues())
        return sum(1 for t_ in ev_ if t_ > 1e-8 * max(ev_ + [1]))
    H = matrix(RealField(200), pari(E0).ellheightmatrix([list(P.xy()) for P in Ps]))
    print(f"   rational points from lines specialised at Bremner's fibre: {len(Ps)}; numerical rank of their height matrix: {numrank(H)}")
    Hb = matrix(RealField(200), pari(E0).ellheightmatrix([list(P.xy()) for P in Ps] + [list(R0.xy())]))
    print(f"   with Bremner's point added: numerical rank {numrank(Hb)}")

# ======================================================================
# Part 2 (run with a second argument 'sections').
#  (a) rank of E over Q(w): Gusic-Tadic injectivity (arXiv:1409.7189, Thm 1.1) at w1 + PARI
#      upper bound; (b) the same for the constant twists E^d, d in <-1, 2, 3> (the
#      non-trivial Galois part of the geometric Mordell-Weil group, Theorem F); (c) a
#      2-descent-shaped point search on E^d; (d) saturation of R_D at a certified fibre
#      (primitivity); (e) the lift test for D-sections over Q and over Q(sqrt d);
#      (f) Bremner's point against R_D (height determinant); (g) twists E^delta by
#      bad-fibre polynomials delta split at Bremner's fibre (bisections through it).
if len(sys.argv) > 2 and sys.argv[2] == 'sections':
    Rq.<ww> = QQ[]
    def topoly(f):
        f = Kw(f); assert f.denominator() == 1
        return Rq(f.numerator().list())
    e = [Rq(0), topoly(-B1K * A2K), topoly(-A1K * B2K)]
    a2w, a4w = topoly(E.a2()), topoly(E.a4())
    prods = [(e[0] - e[1]) * (e[0] - e[2]), (e[1] - e[0]) * (e[1] - e[2]), (e[2] - e[0]) * (e[2] - e[1])]
    polyfacs, constp = set(), set()
    for f in prods:
        F = f.factor()
        for g, _ in F:
            polyfacs.add(g.monic())
        c0 = QQ(F.unit())
        for pr, _ in ZZ(c0.numerator() * c0.denominator()).factor():
            constp.add(pr)
    polyfacs = sorted(polyfacs, key=str); constp = sorted(constp | {2, 3})
    print("   root-difference factors:", polyfacs, " constant primes:", constp)

    def gt_ok(w1, extra=(), extra_consts=()):
        """sufficient form of the Gusic-Tadic condition: the values at w1 of all polynomial
        factors, -1 and the constant primes are independent modulo squares."""
        vals = [QQ(-1)] + [QQ(pr) for pr in sorted(set(constp) | set(extra_consts))]
        for g in list(polyfacs) + [g_ for g_ in extra if g_ not in polyfacs]:
            val = QQ(g(w1))
            if val == 0: return False
            vals.append(val)
        primes = sorted(set(sum([[q for q, _ in ZZ(v.numerator() * v.denominator()).factor()] for v in vals], [])))
        rows = [[1 if v < 0 else 0] + [ZZ(v.numerator() * v.denominator()).valuation(q) % 2 for q in primes] for v in vals]
        return matrix(GF(2), rows).rank() == len(vals)
    CAND = sorted({QQ(k) / dd for dd in (1, 2, 3, 4, 5, 7) for k in range(-40, 41) if k and gcd(k, dd) == 1},
                  key=lambda t: (t.height(), t))
    CERT = [t for t in CAND if gt_ok(t)][:10]
    print("   certified specialisation points:", CERT)
    def Ed(w1, d):
        return EllipticCurve(QQ, [0, d * a2w(w1), 0, d**2 * a4w(w1), 0])
    def rank_bound(d, pts, stop):
        out = []
        for w1 in pts:
            rk = pari(Ed(w1, d).minimal_model()).ellrank()
            out.append((w1, int(rk[0]), int(rk[1])))
            if int(rk[1]) <= stop: break
        return out
    # (a), (b)
    twist_rank = {}
    for d in [1, -1, 2, -2, 3, -3, 6, -6]:
        rb = rank_bound(d, CERT, 1 if d == 1 else 0)
        twist_rank[d] = min(t[2] for t in rb)
        print(f"   E^{d}: specialisation rank bounds {[(str(a_), lo, hi) for a_, lo, hi in rb]} => rank over Q(w) <= {twist_rank[d]}")

    # (c) point search on E^d: x = delta s^2/h^2 (delta in the descent group)
    sup = sorted({g.monic() for g, _ in (a4w * (e[1] - e[2])).factor()}, key=str)
    TEST = [QQ(2), QQ(3), QQ(5), QQ(7), QQ(11) / 3, QQ(13) / 2]
    TEST = [t for t in TEST if a4w(t) * (e[1] - e[2])(t) != 0][:5]
    def search(d, Bs=3, xdeg=4):
        """points of E over Q(w) with x^3 + a2 x^2 + a4 x = d * square (d in Q or Q[w])."""
        dpol = Rq(d)
        hits = {}
        Hs = [Rq(1), ww, ww - 1, ww + 1, ww**2 + 1]
        Ss = []
        for cs in itertools.product(range(-Bs, Bs + 1), repeat=3):
            sp = Rq(list(cs))
            if sp == 0: continue
            lc = [c_ for c_ in cs if c_][0]
            if lc < 0 or gcd(list(cs)) != 1: continue
            Ss.append(sp)
        for consts in itertools.product([1, -1], [1, 2], [1, 3]):
            cc_ = prod(consts)
            for sub_ in itertools.product([0, 1], repeat=len(sup)):
                delta = cc_ * prod([g**k for g, k in zip(sup, sub_)])
                dv = [delta(t) for t in TEST]
                for h in Hs:
                    hv = [h(t) for t in TEST]
                    if 0 in hv: continue
                    for sp in Ss:
                        if delta.degree() + 2 * sp.degree() > xdeg + 2 * h.degree():
                            continue
                        ok = True
                        for t, dvt, hvt in zip(TEST, dv, hv):
                            xv = dvt * (sp(t) / hvt)**2
                            r_ = xv * (xv**2 + a2w(t) * xv + a4w(t))
                            if r_ == 0 or not (r_ / dpol(t)).is_square():
                                ok = False; break
                        if not ok: continue
                        xw = Kw(delta * sp**2) / Kw(h**2)
                        r_ = xw**3 + E.a2() * xw**2 + E.a4() * xw
                        if r_ == 0: continue
                        r_ = r_ / Kw(dpol)
                        num, den = Rq(r_.numerator().list()), Rq(r_.denominator().list())
                        if all(ex % 2 == 0 for _, ex in num.factor()) and all(ex % 2 == 0 for _, ex in den.factor()):
                            c0 = QQ(num.leading_coefficient() / den.leading_coefficient())
                            if c0.is_square():
                                hits[str(xw)] = xw
        return list(hits.values())

    def Kcurve(d):
        Kd = QQ if d == 1 else QuadraticField(d, 'sd')
        FK = FractionField(Kd['w'])
        return Kd, FK, EllipticCurve(FK, [FK(str(c_)) for c_ in E.a_invariants()])
    def Kpoint(d, xw, KK=None):
        """the point (x, sqrt(d) y) of E over Q(sqrt d)(w), as an element of E_K."""
        Kd, FK, EK = KK if KK else Kcurve(d)
        xK = FK(str(xw))
        r_ = xK**3 + EK.a2() * xK**2 + EK.a4() * xK
        num, den = r_.numerator(), r_.denominator()
        yK = FK(num.leading_coefficient().sqrt() * (num / num.leading_coefficient()).sqrt()) / \
             FK(den.leading_coefficient().sqrt() * (den / den.leading_coefficient()).sqrt())
        return Kd, FK, EK, EK(xK, yK)

    def lift_b(R, Kd, FK):
        """branch number on P^1_w of the lift of the D-section q = sqrt(T(R)) (Lemma 6), over Kd-bar."""
        Tr = R[0] / FK(str(A1K * A2K))
        RK = Kd['w']
        n1, d1 = F2(gM1).numerator(), F2(gM1).denominator()
        def toFK(pol):    # a polynomial of Q[w] (as coefficient list) into FK, without string conversion
            return sum(FK(QQ(c_)) * FK.gen()**k for k, c_ in enumerate(pol.list()))
        assert n1.degree(T) == 0 and d1.degree(T) == 0
        g1K = toFK(Rq(n1.polynomial(w).list())) / toFK(Rq(d1.polynomial(w).list()))
        n2, d2 = F2(gM2).numerator(), F2(gM2).denominator()
        P2n = n2.polynomial(T); P2d = d2.polynomial(T)
        g2K = sum(FK(str(QQ(c_))) * Tr**k for k, c_ in enumerate(P2n.list())) / \
              sum(FK(str(QQ(c_))) * Tr**k for k, c_ in enumerate(P2d.list()))
        odd = RK(1)
        for f in (g1K, g2K):
            for part in (f.numerator(), f.denominator()):
                for hh, ex in RK(part).factor():
                    if ex % 2: odd = lcm(odd, hh)
        degs = [(f.denominator().degree() - f.numerator().degree()) % 2 for f in (g1K, g2K)]
        bnum = odd.degree() + (1 if any(degs) else 0)
        if bnum <= 4 and SHOW[0]:
            for nm, f in (("g1", g1K), ("g2", g2K)):
                o_ = RK(1)
                for part in (f.numerator(), f.denominator()):
                    for hh, ex in RK(part).factor():
                        if ex % 2: o_ *= hh
                print(f"        {nm}: odd part {o_.factor() if o_.degree() > 0 else 1}, odd at infinity {bool((f.denominator().degree() - f.numerator().degree()) % 2)}, "
                      f"leading coefficient {f.numerator().leading_coefficient() / f.denominator().leading_coefficient()}")
            print(f"        T(R) = {Tr.numerator().factor()} / {Tr.denominator().factor()}")
            onl = [Lv for Lv in sorted(lines) if vector(QQ, Lv) * P1pt != 0 and T_on_line(Lv) is not None
                   and FK(str(T_on_line(Lv))) == Tr]
            print(f"        plane image is one of the 69 special lines: {onl if onl else 'no'}")
        def sq(f):
            return all(ex % 2 == 0 for _, ex in RK(f.numerator()).factor()) and \
                   all(ex % 2 == 0 for _, ex in RK(f.denominator()).factor()) and \
                   (f.numerator().leading_coefficient() / f.denominator().leading_coefficient()).is_square()
        return bnum, sq(Tr), Tr

    SHOW = [True]
    RD = None
    for (Lv, xw, cls, Tsq) in points:
        if Lv == (0, 0, 1) and cls == 1 and Tsq:
            RD = xw
    print("   R_D (line D = 0): x =", factor(RD))
    # (d) primitivity of R_D: saturation of its specialisation at certified fibres
    for w1 in CERT[:3]:
        E1 = Ed(w1, 1)
        xv = QQ(RD.numerator()(w1) / RD.denominator()(w1))
        P1_ = E1.lift_x(xv)
        phi = E1.isomorphism_to(E1.minimal_model())
        sat = E1.minimal_model().saturation([phi(P1_)])
        print(f"   R_D at w1 = {w1}: index of <R_D(w1)> in its saturation: {sat[1]}, torsion of E(w1): {E1.torsion_order()}")
    # 4-torsion over Q(w)
    for i_ in range(3):
        others = [e[j_] for j_ in range(3) if j_ != i_]
        print(f"   halving (e{i_}, 0): differences square in Q(w)?",
              [bool(Kw(e[i_] - o_).numerator().is_square()) and (QQ(Rq(e[i_] - o_).leading_coefficient()).is_square()) for o_ in others])

    # (e) lift tests
    print("   lift tests (b = branch number on P^1_w; genus <= 1 iff b <= 4 for a rational base):")
    Kd, FK, EK, RDK = Kpoint(1, RD)
    for k in range(0, 4):
        bnum, Tsq_, Tr = lift_b((2 * k + 1) * RDK, Kd, FK)
        print(f"     ({2 * k + 1}) R_D over Q: T square {Tsq_}, b = {bnum}")
    for d in [-1, 2, -2, 3, -3, 6, -6]:
        if twist_rank[d] == 0: continue
        pts_d = search(d)
        print(f"   E^{d}: points found by the search: {len(pts_d)}")
        for xw in pts_d[:6]:
            print(f"     x = {factor(xw.numerator())} / {factor(xw.denominator())}")
        if pts_d:
            xw = min(pts_d, key=lambda t_: (t_.numerator().degree() + t_.denominator().degree(), len(str(t_))))
            KK = Kcurve(d)
            Kd, FK, EK, H = Kpoint(d, xw, KK)
            RDd = Kpoint(d, RD, KK)[3]
            # H has infinite order and is primitive in E^d(Q(w)): saturation at certified fibres
            for w1 in CERT[:3]:
                E1 = Ed(w1, d)
                xv = d * QQ(xw.numerator()(w1) / xw.denominator()(w1))
                P1_ = E1.lift_x(xv)
                phi = E1.isomorphism_to(E1.minimal_model())
                sat = E1.minimal_model().saturation([phi(P1_)])
                print(f"     H at w1 = {w1} on E^{d}: canonical height {phi(P1_).height():.6f}, index in saturation {sat[1]}")
            for j in (-1, 0, 1):
                for k in (-2, -1, 1, 2):
                    R = (2 * j + 1) * RDd + 2 * k * H
                    bnum, Tsq_, Tr = lift_b(R, Kd, FK)
                    print(f"     ({2 * j + 1}) R_D + {2 * k} H over Q(sqrt {d}): T square {Tsq_}, b = {bnum}")
    # (f) Bremner's point against R_D(w0)
    xRD0 = QQ(RD.numerator()(w0) / RD.denominator()(w0))
    PR = E0.lift_x(xRD0)
    Hm = pari(E0).ellheightmatrix([list(PR.xy()), list(R0.xy())])
    print(f"   Bremner: height matrix of (R_D(w0), R0) = {Hm}; determinant {Hm.matdet()}")
    # (g) twists by bad-fibre polynomials split at Bremner's fibre
    print("   bisections through Bremner's fibre: twists E^delta, delta = c * g, g a product of at most two bad-fibre factors, c = g(w0) mod squares")
    badf = sorted({g.monic() for g, _ in (a4w * (e[1] - e[2]) * prods[0] * prods[1]).factor()}, key=str)
    results = []
    for k_ in (1, 2):
        for gs in itertools.combinations(badf, k_):
            g = prod(gs)
            if g.degree() > 4: continue
            gv = QQ(g(w0))
            if gv == 0: continue
            c_ = ZZ(gv.numerator() * gv.denominator()).squarefree_part()
            cps = [q for q, _ in ZZ(c_).factor()]
            DEEP = len(sys.argv) > 3 and sys.argv[3] == 'deep'
            certs = [t for t in CAND if gt_ok(t, extra=gs, extra_consts=cps)][:(40 if DEEP else 6)]
            best = None
            for w1 in certs:
                dv = c_ * g(w1)
                rk = pari(Ed(w1, dv).minimal_model()).ellrank()
                if best is None or int(rk[1]) < best[2]: best = (w1, int(rk[0]), int(rk[1]))
                if best[2] == 0: break
            results.append((c_, gs, best))
            print(f"     delta = {c_} * {g.factor()}: rank of E^delta over Q(w) <= {best[2] if best else '?'} (w1 = {best[0] if best else '-'}; {len(certs)} certified points tried)")
            if best and best[2] >= 1:
                dl = c_ * g
                pts_dl = search(dl, Bs=(3 if DEEP else 2), xdeg=6)
                print(f"       search on E^delta: {len(pts_dl)} points")
                for xw in pts_dl[:4]:
                    xv = QQ(xw.numerator()(w0) / xw.denominator()(w0)) if xw.denominator()(w0) != 0 else None
                    if xv is None:
                        print(f"         x = {factor(xw)}: pole at Bremner's fibre"); continue
                    Pd = E0.lift_x(xv)    # delta(w0) is a square, so the point is rational on E_{w0}
                    Hm3 = pari(E0).ellheightmatrix([list(PR.xy()), list(Pd.xy()), list(R0.xy())])
                    print(f"         x = {factor(xw)}: det of heights (R_D(w0), P(w0), R0) = {Hm3.matdet()}")

# ======================================================================
# Part 3 (second argument 'g1cover DELTA_CONST'): base change to the conic C1: z^2 = delta(w),
# delta = DELTA_CONST * (odd part of g1), on which g1 is a square.  E(Q(C1)) contains R_D and
# P' = (x_P, z y_P) for P on E^delta; the D-sections over C1 are R_D + 2E(Q(C1)); the lift of
# such a bisection of Y to X_7b is the double cover of C1 = P^1_t given by sqrt(g2(T(R))), of
# genus b/2 - 1 (b = number of odd points of g2 on P^1_t; g1 is a square on C1).
if len(sys.argv) > 2 and sys.argv[2] == 'g1cover':
    Rq.<ww> = QQ[]
    n1, d1 = F2(gM1).numerator(), F2(gM1).denominator()
    g1w = Kw(Rq(n1.polynomial(w).list())) / Kw(Rq(d1.polynomial(w).list()))
    odd1 = Rq(1)
    for part in (g1w.numerator(), g1w.denominator()):
        for hh, ex in Rq(part.list()).factor():
            if ex % 2: odd1 *= hh
    dconst = QQ(sys.argv[3])
    delta = dconst * odd1
    assert delta.degree() == 2
    print(f"   C1: z^2 = {delta.factor()};  g1 / delta = {factor(g1w / Kw(delta.list()))} (a square: {(g1w / Kw(delta.list())).numerator().is_square()})")
    z0sq = QQ(delta(w0)); assert z0sq.is_square(); z0 = z0sq.sqrt()
    St.<t> = QQ[]; Ft = St.fraction_field()
    al = delta.leading_coefficient(); dp = delta.derivative()(w0)
    wt = w0 + (2 * z0 * t - dp) / (al - t**2)
    zt = z0 + t * (wt - w0)
    assert Ft(delta(wt)) == zt**2
    def at_t(f):   # f in Kw -> Ft
        f = Kw(f)
        return Ft(f.numerator()(wt)) / Ft(f.denominator()(wt))
    Et = EllipticCurve(Ft, [at_t(c_) for c_ in E.a_invariants()])
    def pt_t(xw, dpol):
        """the point with x = x(w), y = sqrt(rhs) on Et, rhs = dpol * square in Q(w)"""
        r_ = Kw(xw)**3 + E.a2() * Kw(xw)**2 + E.a4() * Kw(xw)
        q_ = r_ / Kw(dpol.list())
        num, den = Rq(q_.numerator().list()), Rq(q_.denominator().list())
        y_ = Kw(num.leading_coefficient().sqrt() * (num / num.leading_coefficient()).sqrt()) / \
             Kw(den.leading_coefficient().sqrt() * (den / den.leading_coefficient()).sqrt())
        yt = at_t(y_) * (zt if dpol.degree() > 0 else 1)
        return Et(at_t(xw), yt)
    RD = next(xw for (Lv, xw, cls, Tsq) in points if Lv == (0, 0, 1))
    RDt = pt_t(RD, Rq(1))
    # points of E^delta: x = delta s^2 / h^2 small search (as in part 2)
    sup = sorted({g.monic() for g, _ in (Rq(Kw(E.a4()).numerator().list()) * delta).factor()}, key=str)
    TEST = [QQ(2), QQ(3), QQ(5), QQ(7), QQ(11) / 3]
    a2w, a4w = Rq(Kw(E.a2()).numerator().list()), Rq(Kw(E.a4()).numerator().list())
    found = {}
    for consts in itertools.product([1, -1], [1, 2], [1, 3]):
        for sub_ in itertools.product([0, 1], repeat=len(sup)):
            dlt = prod(consts) * prod([g**k for g, k in zip(sup, sub_)])
            for cs in itertools.product(range(-2, 3), repeat=3):
                sp_ = Rq(list(cs))
                if sp_ == 0 or dlt.degree() + 2 * sp_.degree() > 6: continue
                ok = True
                for t0 in TEST:
                    xv = dlt(t0) * sp_(t0)**2
                    r_ = xv * (xv**2 + a2w(t0) * xv + a4w(t0))
                    if r_ == 0 or not (r_ / delta(t0)).is_square(): ok = False; break
                if not ok: continue
                xw = Kw((dlt * sp_**2).list())
                r_ = (xw**3 + E.a2() * xw**2 + E.a4() * xw) / Kw(delta.list())
                num, den = Rq(r_.numerator().list()), Rq(r_.denominator().list())
                if num != 0 and num.leading_coefficient().is_square() and num.monic().is_square() and den.monic().is_square() and den.leading_coefficient().is_square():
                    found[str(xw)] = xw
    print(f"   points of E^delta found: {[str(factor(v)) for v in found.values()]}")
    xP = min(found.values(), key=lambda v: len(str(v)))
    Pt = pt_t(xP, delta)
    print(f"   P' from x = {factor(xP)}")
    n2, d2 = F2(gM2).numerator(), F2(gM2).denominator()
    P2n, P2d = n2.polynomial(T), d2.polynomial(T)
    A1A2t = at_t(A1K * A2K)
    def lift_t(R):
        Tr = R[0] / A1A2t
        def sq(f):
            return all(ex % 2 == 0 for _, ex in f.numerator().factor()) and all(ex % 2 == 0 for _, ex in f.denominator().factor()) \
                and (f.numerator().leading_coefficient() / f.denominator().leading_coefficient()).is_square()
        g2t = sum(QQ(c_) * Tr**k for k, c_ in enumerate(P2n.list())) / sum(QQ(c_) * Tr**k for k, c_ in enumerate(P2d.list()))
        g1t = at_t(g1w)
        odd = St(1)
        for f in (g1t, g2t):
            for part in (f.numerator(), f.denominator()):
                for hh, ex in part.factor():
                    if ex % 2: odd = lcm(odd, hh)
        inf_ = any((f.denominator().degree() - f.numerator().degree()) % 2 for f in (g1t, g2t))
        o2 = St(1)
        for part in (g2t.numerator(), g2t.denominator()):
            for hh, ex in part.factor():
                if ex % 2: o2 *= hh
        lc = QQ(g2t.numerator().leading_coefficient() / g2t.denominator().leading_coefficient())
        return sq(Tr), odd.degree() + (1 if inf_ else 0), sq(g1t), o2, lc
    print("   D-bisections R = (2a+1) R_D + 2b P' (a, b small): T square, b(total odd points on P^1_t), g1 square on C1")
    best = []
    for a_ in range(-2, 2):
        for b_ in range(-3, 4):
            if b_ == 0: continue
            R = (2 * a_ + 1) * RDt + 2 * b_ * Pt
            Tsq_, bnum, g1sq, o2, lc = lift_t(R)
            print(f"     ({2 * a_ + 1}) R_D + {2 * b_} P': T square {Tsq_}, g1 square {g1sq}, b = {bnum}")
            if bnum <= 4:
                print(f"        g2 odd part: {o2.factor() if o2.degree() > 0 else 1}; leading class {ZZ(lc.numerator() * lc.denominator()).squarefree_part()}")
            best.append((bnum, a_, b_))
    print("   minimum b:", min(best))

# ======================================================================
# Part 4 (second argument 'exact'): exact independence certificate on Bremner's fibre for
# R_D(w0), R0 (and, in cases 2 and 5, the point P(w0) of the rank-one g1-twist used for the
# bisections, PART3.md section 2).  Method: for a good prime l with q || #E(F_l) (q = 3,
# prime to the rational torsion), multiplication by #E(F_l)/q maps E_{w0}(Q) onto the
# cyclic q-part of E(F_l); a relation sum a_i P_i = torsion with not all a_i divisible by q
# (which exists if any relation does, the torsion being a 2-group) gives a vanishing
# F_q-combination of the discrete logarithms.  Rows from several l of full rank exclude it.
if len(sys.argv) > 2 and sys.argv[2] == 'exact':
    def at0(f):
        f = Kw(f)
        return QQ(f.numerator()(w0) / f.denominator()(w0))
    xRD = next(xw for (Lv, xw, cls, Tsq) in points if Lv == (0, 0, 1))
    pts = [E0.lift_x(at0(xRD)), R0]; labels = ['R_D(w0)', 'R0']
    XP = {2: 2 * (wv**2 - 1), 5: -(wv**2 - 1) * (wv**2 - 2)}   # PART3 section 2, sevenline_mw_g1cover_case*.out
    if CASE in XP:
        pts.append(E0.lift_x(at0(XP[CASE]))); labels.append('P(w0)')
    Em = E0.minimal_model(); phi = E0.isomorphism_to(Em); pts = [phi(P_) for P_ in pts]
    tor = Em.torsion_order(); q = 3
    assert tor % q != 0
    print(f"   exact certificate: points {labels} on the minimal model {Em.a_invariants()}, torsion order {tor}")
    rows, cert = [], []
    for l in primes(5, 20000):
        if Em.discriminant() % l == 0: continue
        El = Em.change_ring(GF(l)); N = El.order()
        if N % q != 0 or N % q**2 == 0: continue
        imgs = []
        for P_ in pts:
            xx, yy = P_.xy()
            imgs.append(El(0) if xx.denominator() % l == 0 else El(GF(l)(xx), GF(l)(yy)))
        imgs = [(N // q) * I for I in imgs]
        g = next((I for I in imgs if I != 0), None)
        if g is None: continue
        logs = [next(k for k in range(q) if k * g == I) for I in imgs]
        if matrix(GF(q), rows + [logs]).rank() > (matrix(GF(q), rows).rank() if rows else 0):
            rows.append(logs); cert.append((l, N, logs))
        if len(rows) == len(pts): break
    for l, N, logs in cert:
        print(f"     l = {l}: #E(F_l) = {N}, logs of (#E/3) * points w.r.t. a generator of the 3-part: {logs}")
    print(f"   rank over F_3 of the certificate matrix: {matrix(GF(q), rows).rank()} of {len(pts)} => points independent: {matrix(GF(q), rows).rank() == len(pts)}")
