# PART4, section 1: the rational six-square families of prior/heights (profiles 012, 021, 102: genus-0
# plane quartics carrying a two-term mark relation). For every six-cell set A6 whose lift over the curve has
# genus <= 1, list the rational parameter values t (rational branches of the normalisation P^1) lying over
# the degenerate locus Delta (cell lines and coincidence lines aS + bD = 0), and whether the fibre of the lift
# there has a rational point (leading coefficients of the cells in one square class within each parity of
# the vanishing order). Also: does the curve pass through P0 = (1:0:0), and does the lift have a rational
# non-degenerate point (search |num|,|den| <= 30).
# Run: PRIV/run6 timeout 600 sage profile_families.sage
from itertools import combinations
R.<x> = QQ[]
F = FractionField(R)
ALL = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
COINC = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1)]
dbl = (x^2 + 1)^2 / (4*x*(x^2 - 1))
PROF = {"012": (dbl, x - dbl), "021": (x, dbl - x), "102": ((dbl + x)/2, (x - dbl)/2)}
def sqcls(v):
    v = QQ(v); return v.sign() * ZZ(v.numerator()*v.denominator()).squarefree_part().abs()
def odd_support(f):
    return {g for g, e in f.factor() if e % 2}
def lift_genus(polys, deg):
    """genus of the (Z/2)^k cover of P^1 given by sqrt of ratios of binary forms of degree deg"""
    supp = {}
    for c, f in polys.items():
        s = {g for g in odd_support(f)}
        if (deg - f.degree()) % 2: s.add('oo')
        supp[c] = frozenset(s)
    keys = list(polys); ref = supp[keys[0]]
    vecs = [supp[c].symmetric_difference(ref) for c in keys[1:]]
    basis = []
    for v in vecs:
        v = set(v)
        for b in basis:
            p = min(b, key=str)
            if p in v: v.symmetric_difference_update(b)
        if v:
            basis.append(v)
    k = len(basis)
    places = set().union(*vecs) if vecs else set()
    b = sum(1 if q == 'oo' else q.degree() for q in places)
    return (4 - 4*2^k + 2^k*b) / 4
def fibre(polys, t0, deg):
    lead = []
    for f in polys:
        if t0 is None:
            e = deg - f.degree(); u = f.leading_coefficient()
        else:
            e = 0; g = f
            while g(t0) == 0:
                g = g // (x - t0); e += 1
            u = g(t0)
        lead.append((e % 2, u))
    return all(len({sqcls(u) for (p, u) in lead if p == par}) <= 1 for par in (0, 1))
for name, (mm, ss) in PROF.items():
    den = lcm([F(mm).denominator(), F(ss).denominator()])
    m, S, D = [R(F(e)*den) for e in (mm, ss, 1)]
    deg = max(p.degree() for p in (m, S, D))
    cell = {c: m + c[0]*S + c[1]*D for c in ALL}
    print(f"== profile {name}: (m:S:D) = ({m.factor()} : {S.factor()} : {D.factor()}), degree {deg}")
    p0 = [t0 for t0 in [r for r, _ in (S.gcd(D)).roots()] if m(t0) != 0]
    if S.degree() < deg and D.degree() < deg and m.degree() == deg: p0.append(None)
    print("   through P0 (rational branches):", p0 or "no")
    deg_t = set()
    for f in [cell[c] for c in ALL] + [a*S + b*D for a, b in COINC]:
        deg_t |= {r for r, _ in f.roots()}
        if f.degree() < deg: deg_t.add(None)
    for A6 in combinations(ALL, 6):
        if any(cell[c] == 0 for c in A6):
            continue
        g = lift_genus({c: cell[c] for c in A6}, deg)
        if g > 1:
            continue
        good = []
        for t0 in sorted(deg_t, key=lambda v: (v is None, v if v is not None else 0)):
            if fibre([cell[c] for c in A6], t0, deg):
                P = (m.leading_coefficient(), S[deg], D[deg]) if t0 is None else (m(t0), S(t0), D(t0))
                good.append(('oo' if t0 is None else t0, P))
        hit = None
        for a in range(-30, 31):
            for b in range(1, 31):
                t0 = QQ(a)/b
                vals = [cell[c](t0) for c in A6]
                P = (m(t0), S(t0), D(t0))
                if 0 in vals or len({P[0] + i*P[1] + j*P[2] for i in (-1,0,1) for j in (-1,0,1)}) < 9:
                    continue
                if len({sqcls(v) for v in vals}) == 1:
                    hit = t0; break
            if hit is not None: break
        print(f"   A6 = {A6}: lift genus {g}; non-degenerate rational point at t = {hit}; "
              f"degenerate rational branches with rational lift: {good if good else 'NONE'}", flush=True)
