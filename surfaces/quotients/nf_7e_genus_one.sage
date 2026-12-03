# The two sections with b = 4 of the fibration of the 7e quotient with M = m+S (pencil 1;
# nf_mw.sage 14 1): their genus-one lifts to X_7e, rational points, Jacobian, and the boards
# at those points (PART4.md, section 2).  Run from this folder: sage nf_7e_genus_one.sage
import json
rec = json.load(open('normal_forms.json'))[14]
print(rec['config'], rec['M'], rec['a'], rec['b'], rec['rest'])
R2.<P, Q> = QQ[]
conds = [R2(k) * prod([R2(f) for f in fs]) for k, fs in rec['conditions']]
alpha, beta, gam, dlt, eps1, eps2 = conds
Rp.<p> = QQ[]; K = Rp.fraction_field()
lin = lambda f: (Rp(f.coefficient({Q: 1})(p**2, 0)), Rp(f.coefficient({Q: 0})(p**2, 0)))
A1, B1 = lin(eps1); A2, B2 = lin(eps2)
E = EllipticCurve(K, [0, K(B1 * A2 + A1 * B2), 0, K(B1 * A2 * A1 * B2), 0])
def pt(xw):
    r_ = xw**3 + E.a2() * xw**2 + E.a4() * xw
    n_, d_ = r_.numerator(), r_.denominator()
    return E(xw, K(n_.leading_coefficient().sqrt() * (n_ / n_.leading_coefficient()).sqrt()) / K(d_.leading_coefficient().sqrt() * (d_ / d_.leading_coefficient()).sqrt()))
G1 = pt(K(2 * (p + 1)**4)); G2 = pt(K(2 * (p - 1) * (p + 1))); R0 = pt(K(-2 * (p - 1) * (p + 1) * (p**2 - 3)))
ff = lambda c: vector(K, [1, c[0], c[1]])
conf = [c for c in json.load(open('../invariants/configurations.json'))['configurations'] if c['name'] == '7e'][0]
for lab, R in [("R0 - 2G1", R0 - 2 * G1), ("R0 - 2G1 + 2G2", R0 - 2 * G1 + 2 * G2)]:
    T = R[0] / (A1 * A2)
    print("==", lab, ": T = Q =", factor(T))
    vals = [K(c(K(p**2), T)) for c in conds]
    for nm, v in zip(['P', 'Q', 'gamma', 'delta', 'eps1', 'eps2'], vals):
        print(f"   {nm} = {factor(v)}")
    pv = (ff(rec['a'][0]) - p**2 * ff(rec['a'][1])).cross_product(ff(rec['b'][0]) - T * ff(rec['b'][1]))
    print("   plane point (m:S:D) ~", [factor(c) for c in pv])
    # lift: t1^2 = gamma, t2^2 = delta; parametrise t1^2 = 2 - p^2 by a
    St.<a> = QQ[]; Ka = St.fraction_field()
    pa = (a**2 - 2 * a - 1) / (a**2 + 1)
    d_a = Ka(vals[3].numerator()(pa)) / Ka(vals[3].denominator()(pa))
    sq = d_a.numerator() * d_a.denominator()
    F = sq.factor(); h = St(F.unit()) * prod([g**(e % 2) for g, e in F])
    print("   lift: y^2 =", h.factor(), " degree", h.degree())
    if h.degree() in (3, 4):
        pts = pari(h).hyperellratpoints(200)
        print("   rational points (height <= 200):", pts[:12], "count", len(pts))
        if len(pts):
            # Weierstrass model via PARI ellfromeqn of y^2 = quartic
            ec = pari.ellfromeqn(pari(f"y^2 - ({h})".replace('a', 'x')))
            Ej = EllipticCurve(QQ, [QQ(c) for c in ec]).minimal_model()
            print("   Jacobian:", Ej.a_invariants(), "conductor", Ej.conductor(), "rank bounds", pari(Ej).ellrank()[:2], "torsion", Ej.torsion_order())
        for pp in pts[:12]:
            a0 = QQ(pp[0])
            try:
                p0 = pa(a0)
                Tv = QQ(T.numerator()(p0) / T.denominator()(p0))
            except ZeroDivisionError:
                continue
            m_, S_, D_ = [QQ(c.numerator()(p0) / c.denominator()(p0)) for c in pv]
            cells = {(i, j): m_ + i * S_ + j * D_ for i in (-1, 0, 1) for j in (-1, 0, 1)}
            kept = [tuple(c) for c in conf['cells']]
            lam = cells[kept[0]]
            sqs = [ (cells[c] / lam).is_square() if lam != 0 else None for c in kept]
            nz = all(cells[c] != 0 for c in kept); distinct = len(set(cells.values())) == 9
            print(f"     a = {a0}: p = {p0}, (m:S:D) = ({m_} : {S_} : {D_}); kept cells all lambda*squares {all(sqs)}; non-zero {nz}; 9 distinct {distinct}")
