# Special fibres of the quadric fibrations of the seven-square surfaces (PART3.md, section 1).
#
# surfaces/picard (Proposition F1) lists the genus-5 fibrations of X~_A coming from quadrics of rank 3
# and 4 containing X_A:
#  * rank 3: a kept triple point p (a full grid line of A); the fibres lie over the lines through p;
#  * rank 4: a four-set T of A with no collinear triple; the two rulings of the quadric
#    sum_{c in T} lambda_c x_c^2 = 0 give two fibrations whose fibres lie over the conics tangent to the
#    four lines of T (a pencil of dual conics through the four dual points), defined over
#    Q(sqrt c_T), c_T = prod lambda_c (PART2.md, item 8).
# A fibre component of geometric genus <= 1 lies over a special member:
#  * rank 3: a line through p and another crossing point of A, or a cell line through p;
#  * rank 4: a degenerate member (a double diagonal line of T), or a conic tangent to a line of
#    E = A \ T, or a conic through a crossing point of two lines of E (the odd places of a smooth member
#    are the six intersections with the E-lines; B <= 4 needs a tangency or two coincidences).
# Every candidate is analysed exactly over its field (Q or a quadratic field): odd places, r, B, genus
# 1 + 2^(r-2)(B - 4) of the components, relation constants kappa (field of the components), and for
# curves over Q the local filter of Theorem L (seven/marks/PART2.md, refereed): 24 | F(1,0,0) and
# solubility of F(1, 8s, 8d) = 0 in Z_2 and F(1, 3s, 3d) = 0 in Z_3.
#
# Run from the repository root: sage exotic/second/scripts/fibres.sage
# Output: exotic/second/data/fibres.json
import itertools, json, os

ROOT = os.getcwd()
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
V = [vector(QQ, (1, i, j)) for (i, j) in CELLS]
cfg = json.load(open(os.path.join(ROOT, 'surfaces', 'invariants', 'configurations.json')))['configurations']
IDX = {c: k for k, c in enumerate(CELLS)}
COINC = [vector(QQ, v) for v in [(0, 1, 0), (0, 0, 1), (0, 1, 1), (0, 1, -1), (0, 1, 2), (0, 1, -2), (0, 2, 1),
                                 (0, 2, -1)]]
K24 = CyclotomicField(24, 'z')


def prim(v):
    v = vector(QQ, v)
    den = lcm([x.denominator() for x in v])
    w = vector(ZZ, den * v)
    g = gcd(list(w))
    w = w / g
    for x in w:
        if x != 0:
            return w if x > 0 else -w
    return w


def collinear(a, b, c):
    return matrix([V[a], V[b], V[c]]).det() == 0


def sqf(x):
    x = QQ(x)
    return ZZ(x.numerator() * x.denominator()).squarefree_part()


# ---------------------------------------------------------------- local filter of Theorem L
def hensel_soluble(F, p, scale, K=6):
    """Is F(1, scale*s, scale*d) = 0 soluble in Z_p? F integral form in m, S, D."""
    R2.<s, d> = ZZ[]
    m_, S_, D_ = F.parent().gens()
    G = F.subs({m_: 1, S_: scale * s, D_: scale * d})
    G = R2(G)
    if G == 0:
        return True
    Gs, Gd = G.derivative(s), G.derivative(d)
    mod = p ^ K
    for a in range(mod):
        for b in range(mod):
            val = G(a, b)
            if val % mod != 0:
                continue
            vg = min([ZZ(Gs(a, b)).valuation(p) if Gs(a, b) != 0 else 99,
                      ZZ(Gd(a, b)).valuation(p) if Gd(a, b) != 0 else 99])
            vf = ZZ(val).valuation(p) if val != 0 else 99
            if vg < 99 and vf > 2 * vg:
                return True
    return False


def filter_L(F):
    """Theorem L filter for a primitive integral form F(m,S,D)."""
    R3 = F.parent()
    m_, S_, D_ = R3.gens()
    c0 = ZZ(F.subs({m_: 1, S_: 0, D_: 0}))
    return {'24_divides_F(1,0,0)': bool(c0 % 24 == 0),
            'Z2_ball': bool(hensel_soluble(F, 2, 8, K=5)),
            'Z3_ball': bool(hensel_soluble(F, 3, 3, K=3))}


# ---------------------------------------------------------------- analysis of a parametrised curve
def analyse(param, cells, K):
    """param: three binary forms over K (birational parametrisation); cells: indices of A."""
    P = param[0].parent()
    active, data = [], []
    for c in cells:
        f = param[0] + CELLS[c][0] * param[1] + CELLS[c][1] * param[2]
        if f == 0:
            continue
        fa = f.factor()
        cst = fa.unit()
        odd = {}
        for g, e in fa:
            lc = g.lc()
            cst *= lc ^ e
            gm = g / lc
            if e % 2:
                odd[gm] = 1
        active.append(c)
        data.append((cst, odd))
    places = []
    for _, od in data:
        for g in od:
            if g not in places:
                places.append(g)
    n = len(active)
    masks = [vector(GF(2), [1 if g in od else 0 for _, od in data]) for g in places]
    ones = vector(GF(2), [1] * n)
    r = matrix(GF(2), masks + [ones]).rank() - 1 if masks else 0
    B = sum(g.degree() for g in places)
    genus = 0 if r == 0 else 1 + 2 ^ (r - 2) * (B - 4)
    # relation constants
    vecs = [vector(GF(2), [1 if g in od else 0 for g in places]) for _, od in data]
    kappas = []
    for bits in itertools.product([0, 1], repeat=n):
        if sum(bits) % 2 or sum(bits) == 0:
            continue
        if sum((vecs[k] for k in range(n) if bits[k]), vector(GF(2), len(places))) == 0:
            kap = prod(data[k][0] for k in range(n) if bits[k])
            kappas.append((tuple(active[k] for k in range(n) if bits[k]), kap))
    # field of the components: K(sqrt kappa)
    if K is QQ:
        classes = sorted({sqf(k) for _, k in kappas})
        gens = []
        for c in classes:
            if c != 1 and all(sqf(c * x) != 1 for x in gens):
                pass
        comp_field = [c for c in classes if c != 1]
        in_KA = None
    else:
        comp_field = [str(k) for _, k in kappas if not K(k).is_square()]
        in_KA = None
    return {'active_cells': [CELLS[c] for c in active], 'B': int(B), 'r': int(r), 'genus': int(genus),
            'components': int(2 ^ (n - 1 - r)), 'places': len(places),
            'kappa': [([CELLS[c] for c in T], (int(sqf(k)) if K is QQ else str(k))) for T, k in kappas]}, kappas


def kappas_in(K, kappas, KA):
    """Are all relation constants squares in KA (K embedded)?"""
    if K is QQ:
        return all(KA(QQ(k)).is_square() for _, k in kappas)
    emb = K.embeddings(KA)
    if not emb:
        return False
    return all(emb[0](k).is_square() for _, k in kappas)


# ---------------------------------------------------------------- lines and conics
def line_param(Lvec, K=QQ):
    """Parametrise the line Lvec . (m,S,D) = 0."""
    R.<t0, t1> = K[]
    ker = matrix(K, [Lvec]).right_kernel().basis()
    a, b = ker
    return [a[k] * t0 + b[k] * t1 for k in range(3)]


def conic_param(M, P, K):
    """Parametrise the conic X^T M X = 0 through the point P (over K)."""
    R.<t0, t1> = K[]
    P = vector(K, P)
    basis = [vector(K, e) for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    W0, W1 = [w for w in basis if matrix(K, [P, w]).rank() == 2][:2]
    if matrix(K, [P, W0, W1]).rank() < 3:
        W1 = [w for w in basis if matrix(K, [P, W0, w]).rank() == 3][0]
    W = [W0[k] * t0 + W1[k] * t1 for k in range(3)]
    q = sum(W[a] * M[a, b] * W[b] for a in range(3) for b in range(3))
    bPW = sum(P[a] * M[a, b] * W[b] for a in range(3) for b in range(3))
    return [q * P[k] - 2 * bPW * W[k] for k in range(3)]


def conic_form(M):
    R3.<m, S, D> = QQ[]
    X = vector(R3, [m, S, D])
    F = X * M.change_ring(QQ) * X
    den = lcm([c.denominator() for c in F.coefficients()])
    F = R3(den * F)
    g = gcd([ZZ(c) for c in F.coefficients()])
    return R3(F / g)


def line_form(Lvec):
    R3.<m, S, D> = QQ[]
    w = prim(Lvec)
    return R3(w[0] * m + w[1] * S + w[2] * D)


def crossing_points(A):
    pts = {}
    for a, b in itertools.combinations(A, 2):
        p = tuple(prim(V[a].cross_product(V[b])))
        pts.setdefault(p, set()).update({a, b})
    return {p: s for p, s in pts.items()}


def degenerate_line(Lvec):
    w = prim(Lvec)
    return any(prim(V[c]) == w for c in range(9)) or any(prim(x) == w for x in COINC)


# ---------------------------------------------------------------- main loop
out = {}
summary = {}
for C in cfg:
    if C['k'] != 7:
        continue
    name = C['name']
    A = sorted(IDX[tuple(x)] for x in C['cells'])
    KA = {'7a': CyclotomicField(8, 'z'), '7f': CyclotomicField(12, 'z')}.get(name, K24)
    triples = [t for t in itertools.combinations(A, 3) if collinear(*t)]
    cross = crossing_points(A)
    records = []
    # ---- rank 3: lines through kept triple points
    for T in triples:
        p = tuple(prim(V[T[0]].cross_product(V[T[1]])))
        seen = set()
        for q in cross:
            if q == p:
                continue
            L = prim(vector(QQ, p).cross_product(vector(QQ, q)))
            if tuple(L) in seen:
                continue
            seen.add(tuple(L))
            res, kap = analyse(line_param(L), A, QQ)
            rec = {'fibration': 'rank3', 'triple': [CELLS[c] for c in T], 'curve': str(line_form(L)),
                   'type': 'line', 'field': 'Q', 'degenerate': bool(degenerate_line(L)),
                   'cell_line': bool(any(prim(V[c]) == prim(L) for c in A))}
            rec.update(res)
            rec['components_over_K_A'] = bool(kappas_in(QQ, kap, KA))
            rec['components_over_Q'] = bool(all(QQ(k).is_square() for _, k in kap))
            rec['filter_L'] = filter_L(line_form(L))
            records.append(rec)
    # ---- rank 4: tangential pencils
    for T in itertools.combinations(A, 4):
        if any(collinear(*t) for t in itertools.combinations(T, 3)):
            continue
        E = [c for c in A if c not in T]
        lam = matrix(QQ, [V[c] for c in T]).left_kernel().basis()[0]
        cT = sqf(prod(lam))
        a = PolynomialRing(QQ, ['a%d' % k for k in range(6)]).gens()
        Qs = matrix(a[0].parent(), [[a[0], a[1], a[2]], [a[1], a[3], a[4]], [a[2], a[4], a[5]]])
        eqs = matrix(QQ, [[(V[c] * Qs * V[c]).monomial_coefficient(g) for g in a] for c in T])
        ker = eqs.right_kernel().basis()
        Q1, Q2 = [matrix(QQ, 3, 3, [k[0], k[1], k[2], k[1], k[3], k[4], k[2], k[4], k[5]]) for k in ker]
        U.<mu, la> = QQ[]
        Qml = mu * Q1 + la * Q2
        # candidate members: tangency to E-lines (linear), through E-crossings (quadratic)
        conds = []
        for e in E:
            conds.append(('tangent to %s' % (CELLS[e],), V[e] * Qml * V[e]))
        Ecross = {}
        for x, y in itertools.combinations(E, 2):
            pt = tuple(prim(V[x].cross_product(V[y])))
            Ecross.setdefault(pt, set()).update({x, y})
        for pt, cs in Ecross.items():
            P = vector(QQ, pt)
            conds.append(('through crossing of %s' % sorted(CELLS[c] for c in cs), P * Qml.adjugate() * P))
        members = {}
        for label, form in conds:
            if form == 0:
                continue
            for fac, _ in form.factor():
                if fac.degree() == 0:
                    continue
                key = str(fac / fac.lc())
                members.setdefault(key, (fac, []))[1].append(label)
        for key, (fac, labels) in members.items():
            # field of the member
            if fac.degree() == 1:
                Kf = QQ
                cmu, cla = -fac.monomial_coefficient(la), fac.monomial_coefficient(mu)
                rootvals = (cmu, cla)
            else:
                g = fac.subs({mu: 1}).univariate_polynomial() if fac.subs({mu: 1}) != 0 else None
                if g is None or g.degree() != 2:
                    # member with mu = 0 etc.: handle generically through a number field
                    g = fac.subs({la: 1}).univariate_polynomial()
                    Kf = NumberField(g / g.lc(), 'w') if g.degree() > 1 else QQ
                    rootvals = (Kf.gen() if Kf is not QQ else -g[0] / g[1], 1)
                else:
                    d = g.discriminant()
                    Kf = QuadraticField(sqf(d), 'w')
                    rt = g.change_ring(Kf).roots()[0][0]
                    rootvals = (1, rt)
            Mst = (Kf(rootvals[0]) * Q1.change_ring(Kf) + Kf(rootvals[1]) * Q2.change_ring(Kf))
            rec = {'fibration': 'rank4', 'T': [CELLS[c] for c in T], 'E': [CELLS[c] for c in E],
                   'ruling_field_class': int(cT), 'conditions': sorted(set(labels)),
                   'field': 'Q' if Kf is QQ else 'Q(sqrt %d)' % sqf(Kf.discriminant())}
            if Mst.det() == 0:
                rec['type'] = 'degenerate member (double diagonal line)'
                records.append(rec)
                continue
            M = Mst.adjugate()
            # a point on the member: an E-crossing it passes through, else a tangency point with T
            Pt = None
            for pt in Ecross:
                if vector(Kf, pt) * M * vector(Kf, pt) == 0:
                    Pt = vector(Kf, pt)
                    break
            if Pt is None:
                Pt = Mst * V[T[0]].change_ring(Kf)
            assert Pt * M * Pt == 0
            par = conic_param(M, Pt, Kf)
            res, kap = analyse(par, A, Kf)
            rec['type'] = 'conic'
            rec.update(res)
            rec['components_over_K_A'] = bool(kappas_in(Kf, kap, KA))
            if Kf is QQ:
                F = conic_form(M)
                rec['curve'] = str(F)
                rec['components_over_Q'] = bool(all(QQ(k).is_square() for _, k in kap))
                rec['filter_L'] = filter_L(F)
            else:
                rec['curve'] = 'conic over %s: matrix %s' % (rec['field'], [str(x) for x in M.list()])
                rec['components_over_Q'] = False
            records.append(rec)
        # degenerate members: the three diagonals of T
        for (x, y), (z, w) in [((T[0], T[1]), (T[2], T[3])), ((T[0], T[2]), (T[1], T[3])),
                               ((T[0], T[3]), (T[1], T[2]))]:
            L = prim(V[x].cross_product(V[y]).cross_product(V[z].cross_product(V[w])))
            res, kap = analyse(line_param(L), A, QQ)
            rec = {'fibration': 'rank4', 'T': [CELLS[c] for c in T], 'E': [CELLS[c] for c in E],
                   'ruling_field_class': int(cT), 'conditions': ['degenerate member: diagonal line'],
                   'type': 'line (support of a degenerate fibre)', 'field': 'Q', 'curve': str(line_form(L)),
                   'degenerate': bool(degenerate_line(L))}
            rec.update(res)
            rec['components_over_K_A'] = bool(kappas_in(QQ, kap, KA))
            rec['components_over_Q'] = bool(all(QQ(k).is_square() for _, k in kap))
            rec['filter_L'] = filter_L(line_form(L))
            records.append(rec)
    low = [r for r in records if r.get('genus') is not None and r.get('genus', 9) <= 1]
    out[name] = records
    nfib = len(triples) + 2 * len([T for T in itertools.combinations(A, 4)
                                   if not any(collinear(*t) for t in itertools.combinations(T, 3))])
    prize = [r for r in low if r.get('components_over_Q') and not r.get('degenerate', False)
             and r.get('type') == 'conic' or (r.get('components_over_Q') and r.get('type', '').startswith('line')
                                              and not r.get('degenerate', True))]
    summary[name] = {'fibrations': nfib, 'special members analysed': len(records),
                     'genus<=1 fibre curves': len(low),
                     'genus<=1 curves with components outside K_A': sum(1 for r in low if not r.get('components_over_K_A', True)),
                     'genus<=1, components over Q, non-degenerate': len(prize),
                     'of these passing the 2-adic and 3-adic filter': sum(1 for r in prize if all(r['filter_L'].values()))}
    print(name, summary[name], flush=True)
json.dump({'summary': summary, 'records': out}, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'fibres.json'), 'w'),
          separators=(",", ":"), default=str)   # compact: the file is large
