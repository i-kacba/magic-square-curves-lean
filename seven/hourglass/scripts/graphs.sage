# Curves of bidegree (1,d) and (d,1) in P^1_u1 x P^1_u2 whose lift to the hourglass surface 7f has geometric
# genus <= 1, and their images in the (m:S:D)-plane (hourglass track; geometric, over Qbar = over Q(zeta6)).
#  Part A: d = 1, graphs of Moebius maps (all of them with weight <= 2).
#  Part B: d = 2, 3: solve for the rational functions realising the admissible profiles found by profiles.py.
#  Part C: plane image of every curve found.
# Run: nice -n 19 timeout 1800 sage seven/hourglass/scripts/graphs.sage
from itertools import permutations, combinations, product

K.<z> = CyclotomicField(6)          # z = zeta6, w = z^2 a primitive cube root of unity
w = z^2
INF = 'oo'
B1 = [INF, K(1), w, w^2]            # branch points of u1 (in this order: oo, 1, w, w2)
B2 = [K(0), K(1), w, w^2]           # branch points of u2 (0, 1, w, w2)
gam1 = dict(zip([str(x) for x in B1], [(1,0,0), (1,1,1), (3,1,0), (3,0,1)]))
gam2 = dict(zip([str(x) for x in B2], [(3,0,0), (3,1,1), (1,1,0), (1,0,1)]))
def add(a, b): return ((a[0]+b[0]) % 4, (a[1]+b[1]) % 2, (a[2]+b[2]) % 2)
def mul(k, a): return ((k*a[0]) % 4, (k*a[1]) % 2, (k*a[2]) % 2)
def order(a):
    for k in (1, 2, 4):
        if mul(k, a) == (0,0,0): return k
def span(gens):
    S = {(0,0,0)}; ch = True
    while ch:
        ch = False
        for x in list(S):
            for g in gens:
                y = add(x, g)
                if y not in S: S.add(y); ch = True
    return S

T.<t> = PolynomialRing(K)
FT = T.fraction_field()

def val_at(fr, p):
    # value of a rational function in t at p in K or INF ; returns K element or INF
    if p == INF:
        n, dd = fr.numerator(), fr.denominator()
        if n.degree() > dd.degree(): return INF
        if n.degree() < dd.degree(): return K(0)
        return n.leading_coefficient()/dd.leading_coefficient()
    dd = fr.denominator()(p)
    if dd == 0: return INF
    return fr.numerator()(p)/dd

def local_data(x1, x2):
    """points of the source P^1_t over the branch lines, with (e1, e2) and monodromy"""
    pts = {}
    def fibre(fr, q):
        # points t (incl. INF) with fr(t) = q, with multiplicity
        out = []
        n, dd = fr.numerator(), fr.denominator()
        deg = max(n.degree(), dd.degree())
        if q == INF:
            poly = dd
        else:
            poly = n - q*dd
        for (fac, e) in poly.factor():
            if fac.degree() == 1:
                out.append((-fac[0]/fac[1], e))
            else:
                # irreducible factor of higher degree: keep it symbolic (points over an extension)
                out.append((fac, e))
        if poly.degree() < deg:
            out.append((INF, deg - poly.degree()))
        return out
    for b in B1:
        for p, e in fibre(x1, b):
            pts.setdefault(str(p), {})['u1'] = (str(b), e)
    for b in B2:
        for p, e in fibre(x2, b):
            pts.setdefault(str(p), {})['u2'] = (str(b), e)
    res = []
    for p, dct in pts.items():
        m = (0,0,0)
        if 'u1' in dct: m = add(m, mul(dct['u1'][1], gam1[dct['u1'][0]]))
        if 'u2' in dct: m = add(m, mul(dct['u2'][1], gam2[dct['u2'][0]]))
        res.append((p, dct, m))
    return res

def lift_genus(x1, x2):
    data = local_data(x1, x2)
    # a higher-degree irreducible factor stands for several conjugate points: count its degree
    wt = 0; gens = []
    for p, dct, m in data:
        mult = 1
        if not p.startswith('oo'):
            try:
                K(p)
            except Exception:
                mult = T(p).degree() if False else 1
        if m != (0,0,0):
            wt += mult*(1 - 1/QQ(order(m))); gens.append(m)
    GD = span(gens)
    return wt, len(GD), 1 + len(GD)*(wt - 2)/2, data

# ---------- Part A: Moebius graphs u2 = mu(u1)
def moebius(pairs):
    rows = []
    for p, q in pairs:
        if p == INF: rows.append([1, 0, -q, 0])
        else: rows.append([p, 1, -q*p, -q])
    ker = matrix(K, rows).right_kernel().basis()
    if len(ker) != 1: return None
    a, b, c, d = ker[0]
    if a*d - b*c == 0: return None
    return FT((a*t + b)/(c*t + d))
found = []
seen = set()
for src in combinations(B1, int(3)):
    for tgt in permutations(B2, int(3)):
        mu = moebius(list(zip(src, tgt)))
        if mu is None or str(mu) in seen: continue
        seen.add(str(mu))
        wt, gd, g, data = lift_genus(FT(t), mu)
        if wt <= 2:
            found.append(("(1,1)", FT(t), mu, wt, gd, g))
print("Part A: Moebius maps sending three points of B1 into B2:", len(seen), "; with lift genus <= 1:", len(found))

# ---------- Part B: degree 2 and 3 (profiles from profiles.py, fibres given by assign/parts)
names1 = [INF, K(1), w, w^2]; names2 = [K(0), K(1), w, w^2]
def solve_profile(d, srcpts, tgtpts, assign_idx, parts):
    nv = 2*(d+1)
    nr = sum(1 for p in parts if p == (2,))
    R = PolynomialRing(K, nv + nr, 'c')
    cs = R.gens()[:nv]; rs = R.gens()[nv:]
    Pc = cs[:d+1]; Qc = cs[d+1:]
    def Pv(x): return sum(Pc[i]*x^i for i in range(d+1))
    def Qv(x): return sum(Qc[i]*x^i for i in range(d+1))
    eqs = []
    for s, ai in zip(srcpts, assign_idx):
        tq = tgtpts[ai]
        if s == INF:
            eqs.append(Pc[d] - tq*Qc[d] if tq != INF else Qc[d])
        else:
            eqs.append(Pv(s) - tq*Qv(s) if tq != INF else Qv(s))
    j = 0
    for k, p in enumerate(parts):
        if p == (2,):
            tq = tgtpts[k]; r = rs[j]; j += 1
            F = (lambda x, tq=tq: Pv(x) - tq*Qv(x)) if tq != INF else (lambda x: Qv(x))
            Fr = F(r)
            dF = sum(i*(Pc[i] - (tq*Qc[i] if tq != INF else 0))*r^(i-1) for i in range(1, d+1)) if tq != INF else sum(i*Qc[i]*r^(i-1) for i in range(1, d+1))
            eqs += [Fr, dF]
    sols = []
    for i0 in range(nv):
        I = R.ideal(eqs + [cs[i0] - 1] + [cs[i] for i in range(i0)])
        if I.dimension() == -1: continue
        for Pr in I.minimal_associated_primes():
            if Pr.dimension() != 0: continue
            V = Pr.variety(K) if Pr.vector_space_dimension() <= 8 else []
            for v in V:
                P = sum(v[Pc[i]]*t^i for i in range(d+1)); Q = sum(v[Qc[i]]*t^i for i in range(d+1))
                if P == 0 or Q == 0: continue
                f = FT(P/Q)
                if max(f.numerator().degree(), f.denominator().degree()) == d:
                    sols.append(f)
            if not V:
                print("      (component not split over K:", Pr.gens()[:3], ")")
    return sols

prof = {"(1,2)": [(('0','0','w','w'), ((),(2,),(),(2,))), (('0','0','w2','w2'), ((),(2,),(2,),())),
          (('0','1','0','1'), ((),(),(2,),(2,))), (('0','1','1','0'), ((),(),(2,),(2,))),
          (('0','w','w','0'), ((),(2,),(),(2,))), (('0','w2','0','w2'), ((),(2,),(2,),())),
          (('1','1','w','w'), ((2,),(),(),(2,))), (('1','1','w2','w2'), ((2,),(),(2,),())),
          (('w','1','w','1'), ((2,),(),(),(2,))), (('w','w2','w','w2'), ((2,),(2,),(),())),
          (('w2','1','1','w2'), ((2,),(),(2,),())), (('w2','w','w','w2'), ((2,),(2,),(),()))],
        "(1,3)": [(('0','1','w','w2'), ((2,),(2,),(2,),(2,)))],
        "(2,1)": [(('1','1','w','w'), ((2,),(),(),(2,))), (('1','1','w2','w2'), ((2,),(),(2,),())),
          (('oo','1','1','oo'), ((),(),(2,),(2,))), (('oo','1','oo','1'), ((),(),(2,),(2,))),
          (('oo','oo','w','w'), ((),(2,),(),(2,))), (('oo','oo','w2','w2'), ((),(2,),(2,),())),
          (('oo','w','w','oo'), ((),(2,),(),(2,))), (('oo','w2','oo','w2'), ((),(2,),(2,),())),
          (('w','1','w','1'), ((2,),(),(),(2,))), (('w','w2','w','w2'), ((2,),(2,),(),())),
          (('w2','1','1','w2'), ((2,),(),(2,),())), (('w2','w','w','w2'), ((2,),(2,),(),()))],
        "(3,1)": [(('oo','1','w','w2'), ((2,),(2,),(2,),(2,)))]}
key2 = {'0': 0, '1': 1, 'w': 2, 'w2': 3}; key1 = {'oo': 0, '1': 1, 'w': 2, 'w2': 3}
for label, plist in prof.items():
    d = int(label[3]) if label.startswith("(1") else int(label[1])
    for assign, parts in plist:
        if label.startswith("(1"):
            fs = solve_profile(d, names1, names2, [key2[a] for a in assign], parts)
            for f in fs:
                wt, gd, g, data = lift_genus(FT(t), f)
                found.append((label, FT(t), f, wt, gd, g))
        else:
            fs = solve_profile(d, names2, names1, [key1[a] for a in assign], parts)
            for f in fs:
                wt, gd, g, data = lift_genus(f, FT(t))
                found.append((label, f, FT(t), wt, gd, g))
        print(label, assign, parts, "->", len(fs), "functions")

# ---------- Part C: plane images
R5.<tt, Vv, M0, S0, D0> = K[]
def plane_image(x1, x2):
    X1 = R5.fraction_field()(x1.numerator()(tt)/x1.denominator()(tt))
    X2 = R5.fraction_field()(x2.numerator()(tt)/x2.denominator()(tt))
    t0 = X1^2*X2 - 2*X1*X2^2 + 1
    t2 = -(X1^2*X2^2 + X1 - 2*X2)
    t1 = -2*Vv
    m_ = t1; S_ = z^2*t0 - z*t2; D_ = -z*t0 + z^2*t2
    Vsq = (X1^3 - 1)*X2*(X2^3 - 1)
    dens = lcm([m_.denominator(), S_.denominator(), D_.denominator(), Vsq.denominator()])
    mP, SP, DP = [R5(x*dens) for x in (m_, S_, D_)]
    Vrel = R5((Vv^2 - Vsq)*Vsq.denominator())
    I = R5.ideal([M0*SP - S0*mP, M0*DP - D0*mP, S0*DP - D0*SP, Vrel])
    J = I.saturation(R5.ideal([dens]))[0].elimination_ideal([tt, Vv])
    gens = [f for f in J.gens() if f != 0]
    if not gens: return None
    f = min(gens, key=lambda f: f.total_degree())
    return [(fac, e) for fac, e in f.factor() if fac.total_degree() > 0]

degenerate = ["M0", "S0", "D0", "S0 + D0", "S0 - D0", "S0 + 2*D0", "S0 - 2*D0", "2*S0 + D0", "2*S0 - D0"]
print("=========== all curves found")
for label, x1, x2, wt, gd, g in found:
    print("----", label, " x1 =", x1, " x2 =", x2, " weight", wt, " |G_D|", gd, " lift genus", g)
    try:
        im = plane_image(x1, x2)
        print("     plane image:", im)
    except Exception as ex:
        print("     plane image failed:", ex)
