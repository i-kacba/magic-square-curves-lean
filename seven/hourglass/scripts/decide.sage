# Exact decision of the profiles that survive the linear sieve (hourglass track, PART2.md §1).
# Input: data/profiles_ab_<surface>.json (profiles_ab.py).  Every survivor comes with a basis of the linear family of
# curves F (bidegree (a, b)) satisfying its linear conditions.  A curve with that profile is a member of the family.
#   dim 1: the family is one curve; analyse it.
#   dim 2: the pencil F0 + t F1.  A curve with the profile satisfies, besides the linear conditions, closed
#          conditions (geometric genus, tangencies off the crossings).  They cannot hold for a general member (a
#          surface of general type is not covered by curves of genus <= 1), and the general member is analysed to
#          confirm this; so the curve is a member at one of finitely many special t: where the singular locus jumps
#          (a component of the singular scheme of the total space lying over a point of the t-line), where a
#          branch-line restriction acquires a new multiple root, where the bidegree drops, and t = oo.
# "Analyse" = factor over the field of definition, discard factors of smaller bidegree (classified elsewhere), and
# for an irreducible factor of bidegree (a, b) compute the geometric genus, the branches over the branch lines
# (Newton polygons in QQbar), the weight w, the group G_D and the genus of the lifts to the surface.  Output: every
# curve of bidegree (a, b) found whose lifts have genus <= 1.
# Run: nice -n 19 timeout 1700 sage decide.sage 7f "7f (2,2) genus 0" [...more keys]
import json, sys
name = sys.argv[1]; keys = sys.argv[2:]
K.<w> = CyclotomicField(3)
CONF = {'7f': ({'oo': (Infinity, (1, 0, 0)), '1': (1, (1, 1, 1)), 'w': (w, (3, 1, 0)), 'w2': (w^2, (3, 0, 1))},
               {'0': (0, (3, 0, 0)), '1': (1, (3, 1, 1)), 'w': (w, (1, 1, 0)), 'w2': (w^2, (1, 0, 1))}),
        '7a': ({'0': (0, (3, 1, 1)), '1': (1, (3, 1, 0)), '-1': (-1, (3, 0, 1)), 'oo': (Infinity, (3, 0, 0))},
               {'0': (0, (1, 1, 1)), '1': (1, (1, 1, 0)), '-1': (-1, (1, 0, 1)), 'oo': (Infinity, (1, 0, 0))})}
def add(a, b): return ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2, (a[2] + b[2]) % 2)
def mul(k, a): return ((k * a[0]) % 4, (k * a[1]) % 2, (k * a[2]) % 2)
def order(a): return next(k for k in (1, 2, 4) if mul(k, a) == (0, 0, 0))
def wt(a): return 0 if a == (0, 0, 0) else 1 - 1/order(a)
def span(gens):
    Sg = {(0, 0, 0)}
    while True:
        new = {add(x, g) for x in Sg for g in gens} | Sg
        if new == Sg: return Sg
        Sg = new

Rq.<x, y> = QQbar[]
T = polygen(QQbar, 'T')

def qb(v): return QQbar(v)

def chart(Fd, d1, d2, inf1, inf2):
    """Fd: dict (i, j) -> QQbar coefficient of u1^i u2^j; the polynomial in the chart (x = u1 or 1/u1, y = ...)"""
    return sum(c * x^((d1 - i) if inf1 else i) * y^((d2 - j) if inf2 else j) for (i, j), c in Fd.items())

def branches(G, x0, y0):
    H = G(x + x0, y + y0)
    supp = {(i, j): c for (i, j), c in H.dict().items() if c != 0}
    if (0, 0) in supp: return None
    J0 = min(j for (i, j) in supp if i == 0)
    pts = sorted(supp); out = []; cur = (0, J0)
    while cur[1] > 0:
        best = None
        for (i, j) in pts:
            if i <= cur[0] or j >= cur[1]: continue
            s = (cur[1] - j) / (i - cur[0])
            if best is None or s > best[0] or (s == best[0] and i > best[1][0]): best = (s, (i, j))
        nxt = best[1]; di, dj = nxt[0] - cur[0], cur[1] - nxt[1]; g = gcd(di, dj)
        E = sum(supp.get((cur[0] + k*(di//g), cur[1] - k*(dj//g)), 0) * T^k for k in range(g + 1))
        if E.gcd(E.derivative()).degree() > 0: out.append('DEGENERATE')
        out += [(dj // g, di // g)] * g
        cur = nxt
    return out

def analyse(Fd, d1, d2, B1, B2):
    """Fd over QQbar, bidegree (deg_u1, deg_u2) = (d1, d2), assumed irreducible.  Returns (points, flags)."""
    pts = []; flags = []
    for k1, (b, g1) in B1.items():
        inf1 = (b == Infinity); x0 = 0 if inf1 else qb(b)
        G = chart(Fd, d1, d2, inf1, False)
        h = G(x0, y)
        if h == 0: flags.append('contains line'); continue
        h = h.univariate_polynomial()
        roots = [(r, False) for r, _ in h.roots(QQbar)]
        if h.degree() < d2: roots.append((QQbar(0), True))
        for c, inf2 in roots:
            GG = chart(Fd, d1, d2, inf1, inf2)
            k2 = None
            for kk, (bb, _) in B2.items():
                if (inf2 and bb == Infinity) or (not inf2 and bb != Infinity and qb(bb) == c): k2 = kk
            brs = branches(GG, x0, c)
            if brs is None: flags.append('not on curve?'); continue
            for br in brs:
                if br == 'DEGENERATE': flags.append('degenerate edge'); continue
                e1, e2 = br
                m = mul(e1, g1) if k2 is None else add(mul(e1, g1), mul(e2, B2[k2][1]))
                pts.append((k1, int(e1), k2, int(e2) if k2 else 0, m))
    for k2, (bb, g2) in B2.items():
        inf2 = (bb == Infinity); y0 = 0 if inf2 else qb(bb)
        G = chart(Fd, d1, d2, False, inf2)
        h = G(x, y0)
        if h == 0: flags.append('contains line'); continue
        h = h.univariate_polynomial()
        for c, _ in h.roots(QQbar):
            if any(bv[0] is not Infinity and qb(bv[0]) == c for bv in B1.values()): continue
            brs = branches(G, c, y0)
            for br in brs:
                if br == 'DEGENERATE': flags.append('degenerate edge'); continue
                pts.append((None, 0, k2, int(br[1]), mul(br[1], g2)))
    return pts, flags

def lift_data(pts, gC):
    ms = [p[4] for p in pts if p[4] != (0, 0, 0)]
    W_ = sum(wt(m) for m in ms); GD = len(span(ms))
    return W_, GD, (GD * (2*gC - 2 + W_) + 2) / 2

def study(F, L, d1, d2, B1, B2, tag, found):
    """F in L[u1, u2]; factor, analyse factors of full bidegree."""
    if F == 0: return
    g1_, g2_ = F.parent().gens()
    for f, mult in F.factor():
        if (f.degree(g1_), f.degree(g2_)) != (d1, d2): continue
        try:
            gC = Curve(f).genus()
        except Exception as ex:
            print("      genus failed", tag, ex); continue
        # a geometrically reducible f (conjugate components of smaller bidegree, classified elsewhere) has
        # negative arithmetic-minus-delta genus here
        if gC > 1 or gC < 0: continue
        emb = L.embeddings(QQbar)[0]
        Fd = {(i, j): emb(c) for (i, j), c in f.dict().items()}
        pts, flags = analyse(Fd, d1, d2, B1, B2)
        W_, GD, gl = lift_data(pts, gC)
        if gl <= 1:
            key = str(sorted((p[0], p[1], p[2], p[3]) for p in pts))
            found.setdefault(key, []).append(dict(tag=tag, genus=int(gC), weight=str(W_), GD=int(GD),
                                                  lift_genus=str(gl), flags=flags, curve=str(f)))
            print("      FOUND", tag, "genus", gC, "w", W_, "|G_D|", GD, "lift genus", gl, flags, flush=True)

def special_ts(F0, F1, d1, d2, B1, B2):
    """irreducible polynomials in t whose roots are the special members of the pencil F0 + t F1 (see the header);
    the second value is a list of warnings (fixed singular points off the crossings)"""
    R3 = PolynomialRing(K, 't, xs, ys'); t, xs, ys = R3.gens()
    R2 = PolynomialRing(K, 'xs, ys'); X2, Y2 = R2.gens()
    out = []; warn = []
    for inf1 in (False, True):
        for inf2 in (False, True):
            def ch(F, R, X, Y):
                return R(sum(c * X^((d1 - i) if inf1 else i) * Y^((d2 - j) if inf2 else j) for (i, j), c in F.dict().items()))
            A0, A1 = ch(F0, R3, xs, ys), ch(F1, R3, xs, ys)
            Ft = A0 + t * A1
            J = R3.ideal([Ft, Ft.derivative(xs), Ft.derivative(ys)])
            P0, P1 = ch(F0, R2, X2, Y2), ch(F1, R2, X2, Y2)
            Z0 = R2.ideal([P0, P1, P0.derivative(X2), P0.derivative(Y2), P1.derivative(X2), P1.derivative(Y2)])
            # singular points of the general member: Z0 x (t-line); remove them, keep what lies over points of t
            if Z0 != R2.ideal(1):
                Z03 = R3.ideal([R3(g_) for g_ in Z0.gens()])
                J = J.saturation(Z03)[0]
            E = J.elimination_ideal([xs, ys])
            for gg in E.gens():
                if gg != 0 and gg.degree(t) > 0: out.append(gg)
            # the fixed singular points: must be crossings (else warn); the local delta jumps where the tangent
            # cone degenerates
            crossings = []
            for k1, (b, _) in B1.items():
                for k2, (bb, _) in B2.items():
                    if (b == Infinity) != inf1 or (bb == Infinity) != inf2: continue
                    crossings.append((0 if inf1 else K(b), 0 if inf2 else K(bb)))
            rest = Z0
            for (p_, q_) in crossings:
                if rest == R2.ideal(1): break
                rest = rest.saturation(R2.ideal([X2 - p_, Y2 - q_]))[0]
            if rest != R2.ideal(1): warn.append(f"fixed singular points off the crossings in chart {inf1, inf2}")
            for (p_, q_) in crossings:
                Q0 = P0(X2 + p_, Y2 + q_); Q1 = P1(X2 + p_, Y2 + q_)
                o0 = min((sum(e_) for e_ in Q0.exponents()), default=99); o1 = min((sum(e_) for e_ in Q1.exponents()), default=99)
                mu = min(o0, o1)
                if mu < 2: continue
                Rt = PolynomialRing(K, 'tt, zz'); tt, zz = Rt.gens()
                cone = sum((Q0.monomial_coefficient(X2^i * Y2^(mu - i)) + tt * Q1.monomial_coefficient(X2^i * Y2^(mu - i))) * zz^i
                           for i in range(mu + 1))
                if cone.degree(zz) >= 2:
                    D = cone.discriminant(zz)
                    if D != 0 and D.degree() > 0: out.append(R3(D(t, 0)))
                co = [cone.coefficient({zz: i}) for i in range(mu + 1)]
                gco = gcd([c_ for c_ in co if c_ != 0]) if any(c_ != 0 for c_ in co) else 0
                if gco != 0 and gco.degree() > 0: out.append(R3(gco(t, 0)))
    for lines, horiz in ((B1, False), (B2, True)):
        for kk, (bb, _) in lines.items():
            Rt = PolynomialRing(K, 'tt, zz'); tt, zz = Rt.gens()
            def restrict(F):
                if bb == Infinity:
                    return Rt(sum(c * zz^(j if not horiz else i) for (i, j), c in F.dict().items()
                                  if (i == d1 if not horiz else j == d2)))
                return Rt(sum(c * (K(bb)^i if not horiz else K(bb)^j) * zz^(j if not horiz else i) for (i, j), c in F.dict().items()))
            r0, r1 = restrict(F0), restrict(F1)
            h = r0 + tt * r1
            if h == 0: continue
            common = gcd(r0, r1) if (r0 != 0 and r1 != 0) else (r0 if r1 == 0 else r1)
            q = h // common if common.degree(zz) > 0 else h
            if q.degree(zz) >= 2:
                D = q.discriminant(zz)
                if D != 0 and D.degree() > 0: out.append(R3(D(t, 0)))
            if common.degree(zz) > 0 and q.degree(zz) >= 1:
                Rr = q.resultant(common, zz)
                if Rr != 0 and Rr.degree() > 0: out.append(R3(Rr(t, 0)))
            lead = h.coefficient({zz: (d2 if not horiz else d1)})
            if lead != 0 and lead.degree(tt) > 0: out.append(R3(lead(t, 0)))
    res = set()
    for gg in out:
        uni = gg.univariate_polynomial() if gg.variables() == (t,) else None
        if uni is None: warn.append(f"non-univariate eliminant {gg}"); continue
        for fac, _ in uni.factor():
            res.add(fac.monic())
    return sorted(res, key=lambda f_: f_.degree()), warn

data = json.load(open(f'profiles_ab_{name}.json'))
summary = {}
for key in keys:
    rec = data.get(key)
    if rec is None: print("no data", key); continue
    a, b = map(int, key.split()[1].strip('()').split(',')); g = int(key.split()[-1])
    B1, B2 = CONF[name]
    if a > b: a, b = b, a; B1, B2 = B2, B1       # profiles_ab.py lists (a, b), a > b, on the swapped configuration
    d1, d2 = b, a                                   # u1-degree b, u2-degree a
    found = {}; undecided = 0; fixedpart = 0
    print("=====", key, ":", len(rec['survivors']), "survivors", flush=True)
    seen = set()
    for n_, sv in enumerate(rec['survivors']):
        if sv['dim'] > 2 or 'basis' not in sv: undecided += 1; continue
        polys = []
        for bas in sv['basis']:
            Rk = PolynomialRing(K, 'u1, u2'); U1, U2 = Rk.gens()
            polys.append(sum((QQ(c[0]) + QQ(c[1]) * w) * U1^int(ij.split(',')[0]) * U2^int(ij.split(',')[1])
                             for ij, c in bas.items()))
        sig = str(polys)
        if sig in seen: continue
        seen.add(sig)
        L = K; Rl.<u1L, u2L> = L[]
        F0 = Rl(polys[0])
        if sv['dim'] == 1:
            study(F0, L, d1, d2, B1, B2, f"#{n_} dim1", found); continue
        F1 = Rl(polys[1])
        if gcd(F0, F1).degree() > 0:      # every member contains a fixed curve: no irreducible member
            fixedpart += 1; continue
        study(F1, L, d1, d2, B1, B2, f"#{n_} t=oo", found)
        study(F0 + Rational(7/3) * F1, L, d1, d2, B1, B2, f"#{n_} general t=7/3", found)
        facs, warn = special_ts(polys[0], polys[1], d1, d2, B1, B2)
        if warn: print("      WARN", f"#{n_}", warn, flush=True); undecided += 1
        for fac in facs:
            if fac.degree() == 1:
                t0 = -fac[0] / fac[1]
                study(F0 + t0 * F1, L, d1, d2, B1, B2, f"#{n_} t={t0}", found)
            else:
                Krel = K.extension(fac, 'th'); M = Krel.absolute_field('al'); fr, to = M.structure()
                th = to(Krel.gen())
                RM = PolynomialRing(M, 'v1, v2')
                FM0 = RM({e_: to(Krel(c)) for e_, c in F0.dict().items()})
                FM1 = RM({e_: to(Krel(c)) for e_, c in F1.dict().items()})
                study(FM0 + th * FM1, M, d1, d2, B1, B2, f"#{n_} t=root of {fac}", found)
    ndim = {}
    for sv in rec['survivors']: ndim[sv['dim']] = ndim.get(sv['dim'], 0) + 1
    print("   survivors by dimension", ndim, "; pencils with a fixed component (no irreducible member):", fixedpart,
          "; undecided (dimension >= 3 or a fixed singular point off the crossings):", undecided)
    print("   distinct curves with lifts of genus <= 1:", len(found))
    for k_, v in found.items(): print("     ", v[0]['tag'], v[0]['genus'], v[0]['weight'], v[0]['GD'], v[0]['lift_genus'], v[0]['curve'][:200])
    summary[key] = dict(found=found, undecided=int(undecided), fixed_component=int(fixedpart),
                        by_dimension={str(k_): int(v_) for k_, v_ in ndim.items()})
json.dump(summary, open(f'decide_{name}.json', 'w'), indent=1)
