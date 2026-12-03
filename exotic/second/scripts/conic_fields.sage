# Fields of definition of the lifted components of the census conics defined over quadratic fields.
#
# For every seven-cell record of search/low-degree/census.json whose conic is defined over
# F = Q(sqrt d) (not over Q): parametrise the conic over F, factor every cell form on it over F, find
# the relation group N (even sets of cells whose product is a constant times a square on the conic)
# and the constants kappa_n in F*/F*^2. The lifted components are defined over F(sqrt kappa_n : n in N)
# (Proposition C2 of search/low-degree, over F). The script checks that every kappa_n is a square in
# K_A = Q(zeta_8) (7a), Q(zeta_12) (7f), Q(zeta_24) (otherwise), i.e. that the components are defined
# over K_A, as Theorem F predicts for negative curves.
#
# Run from the repository root: sage exotic/second/scripts/conic_fields.sage
# Output: exotic/second/data/conic_fields.json
import json, itertools, os

ROOT = os.getcwd()
recs = json.load(open(os.path.join(ROOT, 'search', 'low-degree', 'census.json')))['records']
KA = {'7a': CyclotomicField(8, 'z'), '7f': CyclotomicField(12, 'z')}
K24 = CyclotomicField(24, 'z')
out = []
for r in recs:
    if r['k'] != 7 or r['curve_field'] == 'Q':
        continue
    d = ZZ(r['sqrt_d'])
    F = QuadraticField(d, 'w')
    w = F.gen()
    M = matrix(F, 3, 3, [QQ(a) + QQ(b) * w for a, b in r['conic_matrix_exact']])
    C = Conic(F, M)
    ok, pt = C.has_rational_point(point=True)
    assert ok, r
    par = C.parametrization(point=pt)[0]          # (m, S, D) as forms in two variables
    R = par[0].parent()
    cells = [tuple(c) for c in r['cells']]
    kap, odd = [], []
    facs = set()
    data = []
    for (i, j) in cells:
        f = par[0] + i * par[1] + j * par[2]
        fa = f.factor()
        c = fa.unit()
        od = {}
        for g, e in fa:
            lc = g.lc() if g.lc() != 0 else 1
            gm = g / g.lc() if g.lc() != 0 else g
            c *= lc ^ e
            if e % 2:
                od[gm] = 1
                facs.add(gm)
        data.append((c, od))
    facs = sorted(facs, key=str)
    vecs = [vector(GF(2), [1 if g in od else 0 for g in facs]) for c, od in data]
    n = len(cells)
    # relation group: even subsets with sum of odd-part vectors = 0
    rels = []
    for bits in itertools.product([0, 1], repeat=n):
        if sum(bits) % 2 or sum(bits) == 0:
            continue
        v = sum((vecs[k] for k in range(n) if bits[k]), vector(GF(2), len(facs)))
        if v == 0:
            kappa = prod(data[k][0] for k in range(n) if bits[k])
            rels.append((bits, kappa))
    K = KA.get(r['configuration'], K24)
    emb = F.embeddings(K)[0]
    bad = [(b, str(k)) for b, k in rels if not emb(k).is_square()]
    rank_N = log(len(rels) + 1, 2)
    out.append({'configuration': r['configuration'], 'curve_field': r['curve_field'], 'genus': r['genus'],
                'r': r['r'], 'dim_N': int(rank_N), 'kappas_not_squares_in_K_A': bad})
    print(r['configuration'], r['curve_field'], 'genus', r['genus'], 'dim N =', rank_N,
          '| kappa not a square in K_A:', bad)
print('all components defined over K_A:', all(not x['kappas_not_squares_in_K_A'] for x in out))
json.dump(out, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'conic_fields.json'), 'w'), indent=1)
