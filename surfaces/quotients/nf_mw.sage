# Mordell-Weil groups, sections and the lift test for the elliptic fibrations of all 19
# degree-four seven-line K3 quotients, in the normal forms of PART3.md Proposition 19
# (normal_forms.json).  PART4.md, section 2.
#
# Normal form: conditions alpha = P, beta = Q, gamma(P), delta(Q) (linear), eps1, eps2
# (bilinear) are squares; Y = {alpha, beta, eps1, eps2 squares}, X_A = Y(sqrt gamma, sqrt delta).
# Pencil 1 (lines through P1): base p with P = p^2, fibre D_p: q^2 = T (= Q), r^2 = eps1 =
# A1 T + B1, s^2 = eps2 = A2 T + B2; Jacobian E: y^2 = x(x + B1 A2)(x + A1 B2), x = A1 A2 T.
# Pencil 2: the same with P and Q exchanged.  A section R of E is the image of a section of D
# iff x/(A1 A2), (x + B1 A2)/A2, (x + A1 B2)/A1 are squares; its lift to X_A has branch number
# b = #odd points of gamma(p^2) and delta(T(R)) on P^1_p (Lemma 6).
#
# Run: sage nf_mw.sage IDX PENCIL      (IDX = 0..18 in normal_forms.json, PENCIL = 1 or 2)
import sys, json, itertools

IDX, PENCIL = int(sys.argv[1]), int(sys.argv[2])
rec = json.load(open('normal_forms.json'))[IDX]
R2.<P, Q> = QQ[]
conds = [R2(k) * prod([R2(f) for f in fs]) for k, fs in rec['conditions']]
if PENCIL == 2:
    sw = lambda f: R2(f)(P=Q, Q=P)
    conds = [sw(conds[1]), sw(conds[0]), sw(conds[3]), sw(conds[2]), sw(conds[4]), sw(conds[5])]
alpha, beta, gam, dlt, eps1, eps2 = conds
assert alpha == P and beta == Q, (alpha, beta)
print(f"#{IDX} {rec['config']} M = {rec['M']} pencil {PENCIL}: rho(Y) = {rec['rho']} ({rec['six']}); "
      f"g1 = {gam.factor()}, g2 = {dlt.factor()}, eps = {eps1.factor()}, {eps2.factor()}")

Rp.<p> = QQ[]
Kp = Rp.fraction_field()
def lin_T(f):
    """f(p^2, T) = A T + B with A, B in Q[p]"""
    f = R2(f)
    return Rp(f.coefficient({Q: 1})(p**2, 0)), Rp(f.coefficient({Q: 0})(p**2, 0))
A1, B1 = lin_T(eps1); A2, B2 = lin_T(eps2)
e = [Rp(0), -B1 * A2, -A1 * B2]
E = EllipticCurve(Kp, [0, Kp(-(e[1] + e[2])), 0, Kp(e[1] * e[2]), 0])
print("   E:", E.a_invariants())

# ---- singular fibres (full 2-torsion: Tate's algorithm reduces to valuations of the roots)
def fibre_type(vals):
    a, b, c = vals
    while min(a, b, c) >= 2:
        a, b, c = a - 2, b - 2, c - 2
    if min(a, b, c) == 0:
        n = 2 * (a + b + c)
        return (f"I{n}", n, n - 1) if n > 0 else (None, 0, 0)
    n = 2 * (a + b + c) - 6
    return (f"I{n}*", n + 6, n + 4)
places = {}
for f in (e[1] * e[2] * (e[1] - e[2])).factor():
    g = f[0]
    places[g] = [x.valuation(g) if x != 0 else 99 for x in (e[1], e[2], e[1] - e[2])]
inf_vals = [4 - x.degree() if x != 0 else 99 for x in (e[1], e[2], e[1] - e[2])]
assert min(inf_vals) >= 0, inf_vals
euler, defect, fibres = 0, 0, []
for g, vals in list(places.items()) + [('inf', inf_vals)]:
    name, eu, m1 = fibre_type(vals)
    if name is None: continue
    deg = 1 if g == 'inf' else g.degree()
    euler += deg * eu; defect += deg * m1; fibres.append((name, g, deg))
r_geo = rec['rho'] - 2 - defect
print(f"   singular fibres: {[(n, str(g)) for n, g, d in fibres]}; Euler number {euler}; "
      f"sum (m_v - 1) = {defect}; geometric rank = rho - 2 - {defect} = {r_geo}")
assert euler == 24

# ---- Gusic-Tadic certified specialisation points, rank bounds, point search
def topoly(f):
    f = Kp(f); assert f.denominator() == 1
    return Rp(f.numerator())
prods = [(e[0] - e[1]) * (e[0] - e[2]), (e[1] - e[0]) * (e[1] - e[2]), (e[2] - e[0]) * (e[2] - e[1])]
polyfacs, constp = set(), {2, 3}
for f in prods:
    F = f.factor()
    for g, _ in F: polyfacs.add(g.monic())
    c0 = QQ(F.unit())
    for pr, _ in ZZ(c0.numerator() * c0.denominator()).factor(): constp.add(pr)
polyfacs = sorted(polyfacs, key=str); constp = sorted(constp)
def gt_ok(t):
    vals = [QQ(-1)] + [QQ(pr) for pr in constp]
    for g in polyfacs:
        val = QQ(g(t))
        if val == 0: return False
        vals.append(val)
    primes_ = sorted(set(sum([[q for q, _ in ZZ(v.numerator() * v.denominator()).factor()] for v in vals], [])))
    rows = [[1 if v < 0 else 0] + [ZZ(v.numerator() * v.denominator()).valuation(q) % 2 for q in primes_] for v in vals]
    return matrix(GF(2), rows).rank() == len(vals)
CAND = sorted({QQ(k) / dd for dd in (1, 2, 3, 4, 5, 7) for k in range(-40, 41) if k and gcd(k, dd) == 1},
              key=lambda t: (t.height(), t))
CERT = [t for t in CAND if gt_ok(t)][:8]
CERTIFIED = bool(CERT)
if not CERT:
    CERT = [t for t in CAND if all(g(t) != 0 for g in polyfacs)][:8]
print(f"   specialisation points ({'Gusic-Tadic certified' if CERTIFIED else 'NOT certified'}): {CERT}")
a2p, a4p = topoly(E.a2()), topoly(E.a4())
def Ed(t, d):
    return EllipticCurve(QQ, [0, d * a2p(t), 0, d**2 * a4p(t), 0])

sup = sorted({g.monic() for g, _ in (a4p * (e[1] - e[2])).factor()}, key=str)
TEST = [t for t in [QQ(2), QQ(3), QQ(5), QQ(7), QQ(11) / 3, QQ(13) / 2, QQ(17) / 5] if a4p(t) * (e[1] - e[2])(t) != 0][:5]
def search(d, Bs=3):
    hits = {}
    Hs = [Rp(1), p, p - 1, p + 1]
    Ss = []
    for cs in itertools.product(range(-Bs, Bs + 1), repeat=3):
        if all(c_ == 0 for c_ in cs) or [c_ for c_ in cs if c_][0] < 0 or gcd(list(cs)) != 1: continue
        Ss.append(Rp(list(cs)))
    for consts in itertools.product([1, -1], [1, 2], [1, 3]):
        cc_ = prod(consts)
        for sub_ in itertools.product([0, 1], repeat=len(sup)):
            delta = cc_ * prod([g**k for g, k in zip(sup, sub_)])
            dv = [delta(t) for t in TEST]
            for h in Hs:
                hv = [h(t) for t in TEST]
                if 0 in hv: continue
                for sp in Ss:
                    if delta.degree() + 2 * sp.degree() > 4 + 2 * h.degree(): continue
                    ok = True
                    for t, dvt, hvt in zip(TEST, dv, hv):
                        xv = dvt * (sp(t) / hvt)**2
                        r_ = xv * (xv**2 + a2p(t) * xv + a4p(t))
                        if r_ == 0 or not (r_ / d).is_square(): ok = False; break
                    if not ok: continue
                    xw = Kp(delta * sp**2) / Kp(h**2)
                    r_ = (xw**3 + E.a2() * xw**2 + E.a4() * xw) / d
                    if r_ == 0: continue
                    if r_.numerator().is_square() and r_.denominator().is_square() and \
                       QQ(r_.numerator().leading_coefficient() / r_.denominator().leading_coefficient()).is_square():
                        hits[str(xw)] = xw
    return list(hits.values())

def independent(d, xs, t):
    """a maximal subset of xs whose specialisations at t are independent on E^d(Q) (heights)."""
    E1 = Ed(t, d); chosen = []
    for xw in xs:
        if xw.denominator()(t) == 0: continue
        pt_ = E1.lift_x(d * QQ(xw.numerator()(t) / xw.denominator()(t)))
        trial = chosen + [(xw, pt_)]
        H = E1.height_pairing_matrix([q_ for _, q_ in trial])
        if abs(H.det()) > 1e-6:
            chosen = trial
    return chosen

field = {'7a': [1, -1, 2, -2], '7f': [1, -1, 3, -3]}.get(rec['config'], [1, -1, 2, -2, 3, -3, 6, -6])
gens, total = {}, 0
t0 = CERT[0]
for d in field:
    hi = None
    for t in CERT:
        rk = pari(Ed(t, d).minimal_model()).ellrank()
        hi = int(rk[1]) if hi is None else min(hi, int(rk[1]))
        if hi == 0: break
    xs = search(d) if hi > 0 else []
    ch = independent(d, xs, t0)
    lo = len(ch)
    gens[d] = [xw for xw, _ in ch]
    total += lo
    print(f"   E^{d}: {len(xs)} points found, {lo} independent; specialisation upper bound {hi}"
          + (f"; generators x = {[str(factor(xw)) for xw in gens[d]]}" if lo else ""))
print(f"   sum of the ranks found over the twists = {total}; geometric rank {r_geo}: "
      f"{'complete' if total == r_geo else 'INCOMPLETE'}")
# saturation of the found generators of E(Q(p)) at certified fibres
G = gens[1]
if G:
    for t in CERT[:2]:
        E1 = Ed(t, 1); mm = E1.minimal_model(); phi = E1.isomorphism_to(mm)
        pts_ = [phi(E1.lift_x(QQ(xw.numerator()(t) / xw.denominator()(t)))) for xw in G]
        print(f"   saturation of <generators of E(Q(p))> at p = {t}: index {mm.saturation(pts_)[1]}; torsion {E1.torsion_order()}")

# ---- sections of D over Q and the lift test
def point(xw):
    r_ = xw**3 + E.a2() * xw**2 + E.a4() * xw
    num, den = r_.numerator(), r_.denominator()
    y_ = Kp(num.leading_coefficient().sqrt() * (num / num.leading_coefficient()).sqrt()) / \
         Kp(den.leading_coefficient().sqrt() * (den / den.leading_coefficient()).sqrt())
    return E(xw, y_)
def issq(f):
    f = Kp(f)
    if f == 0: return False
    return f.numerator().is_square() and f.denominator().is_square() and \
        QQ(f.numerator().leading_coefficient() / f.denominator().leading_coefficient()).is_square()
def is_D(R):
    if R == E(0) or R[1] == 0: return False
    x_ = R[0]
    return issq(x_ / (A1 * A2)) and issq((x_ + B1 * A2) / A2) and issq((x_ + A1 * B2) / A1)

# plane point for the degeneracy test and Theorem L
def ff(c): return vector(QQ, [1, c[0], c[1]])
a1v, a2v = ff(rec['a'][0]), ff(rec['a'][1]); b1v, b2v = ff(rec['b'][0]), ff(rec['b'][1])
def plane(Pv, Qv):
    if PENCIL == 2: Pv, Qv = Qv, Pv
    return (a1v - Pv * a2v).cross_product(b1v - Qv * b2v)
DEG = [vector(QQ, [1, i, j]) for i in (-1, 0, 1) for j in (-1, 0, 1)] + \
      [vector(QQ, v) for v in [(0, 1, 0), (0, 0, 1), (0, 1, -1), (0, 1, 1), (0, 1, -2), (0, 1, 2), (0, 2, -1), (0, 2, 1)]]

def vl(n, l, cap):
    n = ZZ(n)
    if n % l**cap == 0: return None
    return n.valuation(l)
def meets_disc(Tr, l, ex, kmax=24):
    """exists p in P^1(Q_l) with S/m, D/m in l^ex Z_l at (P, Q) = (p^2, T(p))?  -> True/False/None"""
    pv = plane(Kp(p**2), Tr)
    den = lcm([Kp(c_).denominator() for c_ in pv])
    pol = [Rp(Kp(c_) * den) for c_ in pv]
    dg = max(f.degree() for f in pol)
    charts = [pol, [Rp(list(reversed(f.list() + [0] * (dg - f.degree())))) for f in pol]]   # p and 1/p
    for ci, F in enumerate(charts):
        cont = lcm([QQ(c_).denominator() for f in F for c_ in f.list()]); F = [f * cont for f in F]
        stack = [(ZZ(r), 1) for r in range(l)] if ci == 0 else [(ZZ(0), 1)]
        while stack:
            r, k = stack.pop()
            vm, vS, vD = [vl(f(r), l, k) for f in F]
            if vm is None:
                if k < kmax: stack += [(r + j * l**k, k + 1) for j in range(l)]
                continue
            ok = True
            for vX in (vS, vD):
                if vX is None:
                    if k - vm < ex: ok = None
                elif vX - vm < ex: ok = False
                if ok is False: break
            if ok: return True
            if ok is None and k < kmax: stack += [(r + j * l**k, k + 1) for j in range(l)]
    return False

def lift_b(R):
    Tr = R[0] / (A1 * A2)
    g1 = Kp(gam(p**2, 0))
    g2 = sum(QQ(dlt.coefficient({Q: k})(0, 0)) * Tr**k for k in range(dlt.degree(Q) + 1))
    odd = Rp(1)
    for f in (g1, g2):
        for part in (f.numerator(), f.denominator()):
            for h, ex in part.factor():
                if ex % 2: odd = lcm(odd, h)
    inf_ = any((f.denominator().degree() - f.numerator().degree()) % 2 for f in (g1, g2))
    pv = plane(Kp(p**2), Tr)
    degen = [list(L) for L in DEG if L * pv == 0]
    return odd.degree() + (1 if inf_ else 0), Tr, degen

r = len(G)
if r == 0:
    print("   E(Q(p)) has rank 0: every section of D over Q lies over a torsion point (T = 0, infinity or a cell zero), hence over a degenerate line")
else:
    Gp = [point(xw) for xw in G]
    T2 = [E(0)] + [E(Kp(x_), 0) for x_ in e]
    R0 = None
    for eps in itertools.product([0, 1], repeat=r):
        for t in T2:
            R = sum((k * g for k, g in zip(eps, Gp)), E(0)) + t
            if all(k == 0 for k in eps): R = R + 2 * Gp[0]
            if is_D(R): R0 = R; break
        if R0 is not None: break
    if R0 is None:
        print("   D has no section over Q(p) (no class of E(Q(p))/2E(Q(p)) is in the image)")
    else:
        print(f"   D-coset representative: x = {factor(R0[0])}")
        seen = set(); rows = []
        for ms in itertools.product(range(-3, 4) if r == 1 else range(-2, 3), repeat=r):
            R = R0 + 2 * sum((k * g for k, g in zip(ms, Gp)), E(0))
            if R == E(0) or R[0] in seen: continue
            seen.add(R[0])
            bnum, Tr, degen = lift_b(R)
            h = sum(abs(k) for k in ms)
            rows.append((bnum, ms, Tr, degen))
        rows.sort(key=lambda t_: (t_[0], str(t_[1])))
        for bnum, ms, Tr, degen in rows[:12]:
            d2 = meets_disc(Tr, 2, 3); d3 = meets_disc(Tr, 3, 1)
            print(f"     R0 + 2*{ms}*G: b = {bnum}, degenerate lines {degen if degen else 'none'}, "
                  f"meets 2-adic disc {d2}, 3-adic disc {d3}")
        nd = [t_ for t_ in rows if not t_[3]]
        print(f"   minimum b over non-degenerate tested sections: {min(t_[0] for t_ in nd) if nd else '-'} "
              f"({len(rows)} sections, {len(nd)} non-degenerate)")

# ---- Bremner's board (7b only): its point R0 on its fibre, exact independence from the
# generators of E(Q(p)) (reduction modulo l onto the 3-part, as in sevenline_mw.sage part 4),
# hence (trace argument, PART3.md Corollary 18) it lies on no section over any number field.
if rec['config'] == '7b' and len(sys.argv) > 3 and sys.argv[3] == 'bremner':
    PBR = vector(QQ, [180625, -41496, 138600])
    av, bv = (a1v, a2v), (b1v, b2v)
    P0, Q0 = QQ(a1v * PBR / (a2v * PBR)), QQ(b1v * PBR / (b2v * PBR))
    if PENCIL == 2: P0, Q0 = Q0, P0
    assert P0.is_square() and Q0.is_square()
    p0 = P0.sqrt()
    E0 = EllipticCurve(QQ, [0, a2p(p0), 0, a4p(p0), 0])
    x0 = (A1 * A2)(p0) * Q0
    R0 = E0.lift_x(x0)
    gens0 = [E0.lift_x(QQ(xw.numerator()(p0) / xw.denominator()(p0))) for xw in G]
    pts = gens0 + [R0]
    Em = E0.minimal_model(); phi = E0.isomorphism_to(Em); pts = [phi(P_) for P_ in pts]
    print(f"   Bremner: P0 = {P0}, Q0 = {Q0}, p0 = {p0}; fibre rank bounds {pari(Em).ellrank()[:2]}, torsion {Em.torsion_order()}")
    q = 3; assert Em.torsion_order() % q != 0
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
    print(f"   Bremner certificate (generators of E(Q(p)) at p0, then R0): {cert}; independent: {matrix(GF(q), rows).rank() == len(pts)}")
