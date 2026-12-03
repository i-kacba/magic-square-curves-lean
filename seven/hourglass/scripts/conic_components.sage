# The curves in P^1_u1 x P^1_u2 over the genus-one conics of 7f (hourglass track; exact).
# The plane curve Q_A = (2m^2-2SD)^2 - 3m^2(S-D)^2 (the two conics C_A^+-) pulls back to Km(E1 x E2) and projects to
# P^1 x P^1 as {Q_A(4V^2, S, D) = 0}, V^2 = (u1^3-1) u2 (u2^3-1).  Factor it over Q(zeta12), report the bidegree and
# geometric genus of every component, and for every component compute its ramification profile in the sense of
# orbifold.profiles: the branches of the curve over each branch line, with local degrees (Newton polygons, exact in
# QQbar), the inertia m_y = e1 gamma + e2 gamma', the weight w, the group G_D, the number and genus of the lifts.
# Run: nice -n 19 timeout 1700 sage seven/hourglass/scripts/conic_components.sage
import json
K.<e> = CyclotomicField(12)
z = e^2                       # zeta6
w3 = e^4                      # omega = zeta3 = -1/2 + sqrt(-3)/2 (default embedding)
R.<u1, u2> = K[]
t0 = u1^2*u2 - 2*u1*u2^2 + 1
t2 = -(u1^2*u2^2 + u1 - 2*u2)
V2 = (u1^3 - 1)*u2*(u2^3 - 1)
S = z^2*t0 - z*t2
D = -z*t0 + z^2*t2
m2 = 4*V2
QA = (2*m2 - 2*S*D)^2 - 3*m2*(S - D)^2
QB = (2*m2 + 2*S*(S + D))^2 - 3*m2*(2*S + D)^2
QC = (2*m2 + 2*D*(S + D))^2 - 3*m2*(S + 2*D)^2

# inertia in Z/4 x Z/2 x Z/2 (orbifold.py, CONFIGS['7f'])
B1 = {'oo': (Infinity, (1, 0, 0)), '1': (1, (1, 1, 1)), 'w': (w3, (3, 1, 0)), 'w2': (w3^2, (3, 0, 1))}
B2 = {'0': (0, (3, 0, 0)), '1': (1, (3, 1, 1)), 'w': (w3, (1, 1, 0)), 'w2': (w3^2, (1, 0, 1))}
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

emb = K.hom([QQbar(exp(2*pi*I/12))])
Rq.<x, y> = QQbar[]
T = polygen(QQbar, 'T')

def chart(f, inf1, inf2):
    """f(u1,u2) in the chart x = u1 or 1/u1, y = u2 or 1/u2, as a polynomial over QQbar"""
    d1, d2 = f.degree(u1), f.degree(u2)
    g = 0
    for (i, j), c in f.dict().items():
        a = (d1 - i) if inf1 else i
        b = (d2 - j) if inf2 else j
        g += emb(c) * x^a * y^b
    return g

def branches(G, x0, y0):
    """branches of G = 0 at (x0, y0): list of (ord x, ord y); flags a degenerate edge"""
    H = G(x + x0, y + y0)
    supp = {(i, j): c for (i, j), c in H.dict().items() if c != 0}
    assert (0, 0) not in supp
    # lower-left Newton polygon from the y-axis to the x-axis
    J0 = min(j for (i, j) in supp if i == 0)
    I0 = min(i for (i, j) in supp if j == 0)
    pts = sorted(supp)
    out = []; cur = (0, J0)
    while cur[1] > 0:
        best = None
        for (i, j) in pts:
            if i <= cur[0] or j >= cur[1]: continue
            s = (cur[1] - j) / (i - cur[0])          # descent per unit step to the right
            if best is None or s > best[0] or (s == best[0] and i > best[1][0]): best = (s, (i, j))
        nxt = best[1]
        di, dj = nxt[0] - cur[0], cur[1] - nxt[1]
        g = gcd(di, dj)
        E = sum(supp.get((cur[0] + k*(di//g), cur[1] - k*(dj//g)), 0) * T^k for k in range(g + 1))
        sqf = E.gcd(E.derivative()).degree() == 0
        out += [(dj // g, di // g)] * g
        if not sqf: out.append(('DEGENERATE', di, dj))
        cur = nxt
    return out

def profile(f):
    pts = []                                         # (B1 key or None, e1, B2 key or None, e2, m)
    for k1, (b, g1) in B1.items():
        inf1 = (b == Infinity)
        G = chart(f, inf1, False); x0 = 0 if inf1 else QQbar(emb(K(b)))
        h = G(x0, y).univariate_polynomial() if G(x0, y) != 0 else None
        roots = [(r, False) for r, _ in h.roots(QQbar)] if h is not None else []
        if h is not None and h.degree() < f.degree(u2): roots.append((QQbar(0), True))   # u2 = oo
        for c, inf2 in roots:
            GG = chart(f, inf1, inf2)
            k2 = None
            if not inf2:
                for kk, (bb, _) in B2.items():
                    if QQbar(emb(K(bb))) == c: k2 = kk
            for br in branches(GG, x0, c):
                if br[0] == 'DEGENERATE': pts.append(br); continue
                e1, e2 = br
                m = mul(e1, g1) if k2 is None else add(mul(e1, g1), mul(e2, B2[k2][1]))
                pts.append((k1, int(e1), k2, int(e2) if k2 else 0, m))
    for k2, (bb, g2) in B2.items():
        G = chart(f, False, False); y0 = QQbar(emb(K(bb)))
        h = G(x, y0).univariate_polynomial()
        for c, _ in h.roots(QQbar):
            # skip the crossings (already listed above); compared numerically: B1 holds Infinity next to field elements
            if any(abs(CC(c) - CC(emb(K(bv[0])))) < 1e-9 for bv in B1.values() if bv[0] is not Infinity): continue
            for br in branches(G, c, y0):
                if br[0] == 'DEGENERATE': pts.append(br); continue
                e1, e2 = br
                pts.append((None, 0, k2, int(e2), mul(e2, g2)))
    return pts

results = []
for nm, Qx in (("Q_A", QA), ("Q_B", QB), ("Q_C", QC)):
    F = Qx.factor()
    print("=====", nm, " bidegree of the whole:", (Qx.degree(u1), Qx.degree(u2)))
    for f, mult in F:
        print("   factor of bidegree", (f.degree(u1), f.degree(u2)), "multiplicity", mult, ":", f if f.total_degree() <= 2 else "(long)")
        if f.degree(u1) >= 1 and f.degree(u2) >= 1:
            gC = Curve(f).genus()
            pts = profile(f)
            bad = [p for p in pts if p[0] == 'DEGENERATE']
            ms = [p[4] for p in pts if not p[0] == 'DEGENERATE' and p[4] != (0, 0, 0)]
            W = sum(wt(m) for m in ms); GD = len(span(ms))
            gD = (GD * (2*gC - 2 + W) + 2) / 2
            print("      geometric genus", gC, "; weight", W, "; |G_D|", GD, "; lifts:", 16 // GD, "of genus", gD,
                  "; degenerate edges:", bad)
            for p in pts:
                if not p[0] == 'DEGENERATE' and (p[0] is None or p[2] is not None or p[1] > 1):
                    print("         ", p)
            results.append(dict(quartic=nm, bidegree=[int(f.degree(u1)), int(f.degree(u2))], genus=int(gC),
                                weight=str(W), GD=int(GD), lifts=int(16 // GD), lift_genus=str(gD),
                                points=[[p[0], int(p[1]), p[2], int(p[3]), [int(v) for v in p[4]]] for p in pts if not p[0] == 'DEGENERATE']))
json.dump(results, open('conic_components.json', 'w'), indent=1)
