# Saturation of the explicit curve lattice of X~_A (REPORT.md, section S).
#
# L' = Z-span of the explicit generators (xa_<NAME>_gens.json, Gram in xa_<NAME>_gram.json) and of
# K = (1/2) pi^*H.  NS(X~_A)/L' is finite.  For a prime l, the kernel L_l of L'/lL' -> NS/lNS
# consists of classes v with v/l in NS; it lies in the radical R_l of the form mod l and is stable
# under every isometry group preserving NS, here G~ = <sign changes, Galois>, a 2-group.
#   l = 2 (Stoll-Testa, Theorem 3.4): if L_2 != 0 it contains a non-zero G~-fixed vector v, and v/2 in
#     NS forces (v/2)^2 + K.(v/2) to be even (Wu), i.e. v.v + 2 K.v = 0 mod 8.  So if no non-zero
#     fixed vector of R_2 passes this test, [NS : L'] is odd.
#   l odd: |G| is prime to l, so L' (x) Z_l is the orthogonal sum of its isotypic pieces and so is
#     NS (x) Z_l; an l-index can only occur in a piece whose discriminant has l-valuation >= 2.
# Also: the Galois-invariant part L'^Gal (saturated in L'), its Gram matrix and determinant.
# Usage: sage saturation.sage NAME   -> sat_<NAME>.json
import json, os, sys, itertools
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
NAME = sys.argv[1]
PREFIX = os.environ.get('XA_PREFIX', 'xa2')       # 'xa' = the refereed generator system of section L
meta = json.load(open(os.path.join(HERE, f'{PREFIX}_{NAME}_gens.json')))
M = matrix(ZZ, json.load(open(os.path.join(HERE, f'{PREFIX}_{NAME}_gram.json'))))
HAS_SIGNS = all('basis_T' in g for g in meta if g['kind'] == 'comp')
N = len(meta)
cells = sorted({int(c) for g in meta if g['kind'] == 'node' for c in list(g['triple']) + [int(d) for d in g['eps']]}
               | {int(c) for g in meta if g['kind'] == 'comp' for T in g.get('basis_T', []) for c in T})

# ---------------------------------------------------------------- K
Mq = M.change_ring(QQ)
node_idx = [j for j, h in enumerate(meta) if h['kind'] == 'node']
Kvec = None
seen_curves = set()
for i, g in enumerate(meta):
    if g['kind'] == 'comp' and g['deg'] == 1 and g.get('branch') is None and g['curve'] not in seen_curves:
        seen_curves.add(g['curve'])
        v = vector(QQ, N)
        for j, h in enumerate(meta):
            if h['kind'] == 'comp' and h['curve'] == g['curve']:
                v[j] = 1
        v = v / 2
        if all((v * Mq)[j] == 0 for j in node_idx):
            Kvec = v
            break
assert Kvec * Mq * Kvec == 16

# ---------------------------------------------------------------- group actions on generators
key = {}
for i, g in enumerate(meta):
    if g['kind'] == 'node':
        key[('node', tuple(g['triple']), tuple(sorted((int(d), e) for d, e in g['eps'].items())))] = i
    else:
        key[('comp', g['curve'], g['mask'])] = i


def node_key(g, eps):
    d0 = min(eps)
    s0 = eps[d0]
    return ('node', tuple(g['triple']), tuple(sorted((d, e * s0) for d, e in eps.items())))


def sign_change(c, i):
    g = meta[i]
    if g['kind'] == 'node':
        eps = {int(d): e for d, e in g['eps'].items()}
        if c in eps:
            eps[c] = -eps[c]
        return key[node_key(g, eps)]
    flip = sum(1 << k for k, T in enumerate(g['basis_T']) if c in T)
    return key[('comp', g['curve'], g['mask'] ^^ flip)]


classes = set()
for g in meta:
    vals = list(g['sqf_l'].values()) if g['kind'] == 'node' else g['basis_c']
    for c in vals:
        if c < 0:
            classes.add(-1)
        for q in ZZ(abs(c)).prime_factors():
            classes.add(int(q))
S = sorted(classes)


def divides(q, c):
    return (c < 0) if q == -1 else (c % q == 0)


def galois(q, i):
    g = meta[i]
    if g['kind'] == 'node':
        eps = {int(d): e * (-1 if divides(q, g['sqf_l'][d]) else 1) for d, e in g['eps'].items()}
        return key[node_key(g, eps)]
    flip = sum(1 << k for k, c in enumerate(g['basis_c']) if divides(q, c))
    return key[('comp', g['curve'], g['mask'] ^^ flip)]


perms_G = [[sign_change(c, i) for i in range(N)] for c in cells] if HAS_SIGNS else []
perms_Gal = [[galois(q, i) for i in range(N)] for q in S]
for P in perms_G + perms_Gal:
    Pm = matrix(ZZ, N, N, {(P[i], i): 1 for i in range(N)})
    assert Pm.transpose() * M * Pm == M

# ---------------------------------------------------------------- a Z-basis of L' = <generators, K>
GA = block_matrix([[Mq, (Mq * Kvec).column()], [(Kvec * Mq).row(), matrix(QQ, [[16]])]])
NN = N + 1
sel = GA.pivot_rows()
G0 = GA.matrix_from_rows_and_columns(sel, sel)
rho = len(sel)
Cc = GA.matrix_from_columns(sel) * G0.inverse()          # coordinates of every generator (and K)
den = lcm([x.denominator() for x in Cc.list()] + [1])
H, U = (Cc * den).change_ring(ZZ).echelon_form(transformation=True)
nz = [i for i in range(H.nrows()) if H.row(i) != 0]
H = H.matrix_from_rows(nz)
U = U.matrix_from_rows(nz)
assert H.nrows() == rho
Z = H.change_ring(QQ) / den                              # basis, in sel coordinates
Zinv = Z.inverse()
GL = (Z * G0 * Z.transpose()).change_ring(ZZ)
coords = Cc * Zinv                                       # generator j -> coordinates in the basis
assert all(x in ZZ for x in coords.list())
coords = coords.change_ring(ZZ)
kc = coords.row(N)                                       # K


def action_matrix(P):
    Pfull = list(P) + [N]                                # K is fixed
    rows = []
    for i in range(rho):
        r = vector(ZZ, rho)
        for j, u in U.row(i).dict().items():
            r += u * coords.row(Pfull[j])
        rows.append(r)
    A = matrix(ZZ, rows)
    assert A * GL * A.transpose() == GL
    return A


AG = [action_matrix(P) for P in perms_G]
AGal = [action_matrix(P) for P in perms_Gal]
det = GL.det()
print(NAME, 'rank', rho, 'det(L\') =', det, '=', factor(det))


def two_test(Gm, kcoord, mats, label):
    """Stoll-Testa test at 2 on the lattice with Gram Gm, K-coordinates kcoord, group matrices mats."""
    F2 = GF(2)
    R2 = Gm.change_ring(F2).left_kernel()
    fixed = R2
    for Am in mats:
        fixed = fixed.intersection((Am - 1).change_ring(F2).left_kernel())
    surv = []
    if HAS_SIGNS and fixed.dimension() <= 22:
        for v in fixed:
            if v == 0:
                continue
            w = vector(ZZ, [ZZ(x) for x in v])
            if (w * Gm * w + 2 * (kcoord * Gm * w)) % 8 == 0:
                surv.append(w)
    print(f'  [{label}] dim radical mod 2: {R2.dimension()}, G~-fixed: {fixed.dimension()}, '
          f'passing Wu: {len(surv)}')
    return R2.dimension(), fixed.dimension(), surv


rad0, fix0, surv0 = two_test(GL, kc, AG + AGal, "L'")

# ---------------------------------------------------------------- Campedelli glue (section S)
# For an admissible Fano structure L on A, S~_L = X~/H_L is a Campedelli surface with
# NS(S~_L)/tors = I_{1,7} (unimodular), containing ZK + A1(-1)^7 with index 16; the seven roots are the
# node classes E_p (one for each 4-set of W_L containing a collinear triple p) and r_T = M+ - K + sum E
# (M a diagonal of the quadrilateral of T); seven/campedelli/REPORT.md, Proposition 6.1.  Their
# pull-backs lie in L'; the 16 glue classes (half-sums) pull back to classes of NS(X~_A).  We find the
# half-sums w/2 with w in 2 L'^dual (necessary) and adjoin those not already in L'.
from grid import load_configurations, TRIPLES, CELLS
Aset = set(load_configurations()[NAME])
Acells = sorted(Aset)
trip_A = [t for t in TRIPLES if t <= Aset]
R3.<m_, S_, D_> = QQ[]
LFq = [m_ + i * S_ + j * D_ for (i, j) in CELLS]
STD = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]
structs = set()
for perm in Permutations(Acells):
    structs.add(frozenset(frozenset(perm[i] for i in ln) for ln in STD))
admissible = [Ls for Ls in structs if not any(frozenset(t) in Ls for t in trip_A)]
print('  Fano structures:', len(structs), 'admissible:', len(admissible))
Kfull = vector(QQ, NN); Kfull[N] = 1


def node_orbit(t):
    v = vector(QQ, NN)
    for j, g in enumerate(meta):
        if g['kind'] == 'node' and frozenset(g['triple']) == frozenset(t):
            v[j] = 1
    return v


def line_eq(a, b, c, e):
    P1 = vector(QQ, [LFq[a].monomial_coefficient(x) for x in (m_, S_, D_)]).cross_product(
        vector(QQ, [LFq[b].monomial_coefficient(x) for x in (m_, S_, D_)]))
    P2 = vector(QQ, [LFq[c].monomial_coefficient(x) for x in (m_, S_, D_)]).cross_product(
        vector(QQ, [LFq[e].monomial_coefficient(x) for x in (m_, S_, D_)]))
    ln = P1.cross_product(P2)
    F = ln[0] * m_ + ln[1] * S_ + ln[2] * D_
    return F / F.lc(), (P1, P2)


def r_class(T):
    a, b, c, e = sorted(T)
    tkey = ','.join(map(str, sorted(T)))
    for (x1, x2), (x3, x4) in (((a, b), (c, e)), ((a, c), (b, e)), ((a, e), (b, c))):
        F, (P1, P2) = line_eq(x1, x2, x3, x4)
        lab = str(F).replace('m_', 'm').replace('S_', 'S').replace('D_', 'D')
        comps = [j for j, g in enumerate(meta) if g['kind'] == 'comp' and g.get('branch') is None
                 and g['eq'] == lab]
        if not comps or tkey not in meta[comps[0]]['tau']:
            continue
        v = vector(QQ, NN)
        for j in comps:
            if meta[j]['tau'][tkey] == 1:
                v[j] = 1
        v -= Kfull
        for t in trip_A:
            p = None
            from grid import POINTS
            for pt, cs in POINTS.items():
                if frozenset(cs) == frozenset(t):
                    p = pt
            if F(*p) == 0:
                v += node_orbit(t)
        return v, lab
    return None, None


GAq = GA
def gram(u, w):
    return u * GAq * w


new_classes = []
glue_report = []
transfer_data = []
coordsQ = coords.change_ring(QQ)
for Ls in (admissible if HAS_SIGNS else []):
    W4 = [frozenset(Aset - ln) for ln in Ls]
    roots, labels = [], []
    ok = True
    for T in W4:
        inside = [t for t in trip_A if t <= T]
        if inside:
            roots.append(node_orbit(inside[0])); labels.append(f'E{sorted(inside[0])}')
        else:
            v, lab = r_class(T)
            if v is None:
                ok = False
                break
            roots.append(v); labels.append(f'r{sorted(T)}[{lab}]')
    if not ok:
        glue_report.append({'L': [sorted(l) for l in Ls], 'status': 'no diagonal found'})
        continue
    xs = [Kfull] + roots
    Gx = matrix(QQ, [[gram(u, w) for w in xs] for u in xs])
    expect = diagonal_matrix(QQ, [16] + [-16] * 7)
    if Gx != expect:
        glue_report.append({'L': [sorted(l) for l in Ls], 'status': 'Gram mismatch', 'gram': str(Gx)})
        continue
    Xc = matrix(QQ, xs) * coordsQ                     # rows: the 8 classes in L' coordinates
    transfer_data.append(Xc.change_ring(ZZ))
    passing = []
    for a in itertools.product([0, 1], repeat=8):
        if a[0] != sum(a[1:]) % 2 or not any(a):
            continue
        w = vector(QQ, a) * Xc
        if any((x / 2) not in ZZ for x in (w * GL)):
            continue
        h = w / 2
        if (h * GL * h + kc * GL * h) not in ZZ or ZZ(h * GL * h + kc * GL * h) % 2:
            continue
        passing.append((a, w))
    new = [w / 2 for a, w in passing if any(x / 2 not in ZZ for x in w)]
    glue_report.append({'L': [sorted(l) for l in Ls], 'roots': labels, 'passing': len(passing),
                        'new': len(new)})
    new_classes += new
print('  glue: per admissible structure (passing half-sums, of them not in L\'):',
      [(g.get('passing'), g.get('new')) for g in glue_report])
if new_classes:
    Big = matrix(QQ, list(identity_matrix(QQ, rho).rows()) + new_classes)
    dn = lcm([x.denominator() for x in Big.list()])
    H2 = (Big * dn).change_ring(ZZ).echelon_form()
    Z2 = H2.matrix_from_rows([i for i in range(H2.nrows()) if H2.row(i) != 0]).change_ring(QQ) / dn
    GL2 = Z2 * GL * Z2.transpose()
    assert all(x in ZZ for x in GL2.list())
    GL2 = GL2.change_ring(ZZ)
    Z2i = Z2.inverse()
    kc2 = vector(QQ, kc) * Z2i
    mats2 = []
    for Am in AG + AGal:
        A2 = Z2 * Am * Z2i
        assert all(x in ZZ for x in A2.list()), 'enlarged lattice not stable'
        mats2.append(A2.change_ring(ZZ))
    print("  L'' = L' + glue: index", (det / GL2.det()).sqrt(), 'det', GL2.det(), '=', factor(GL2.det()))
    rad1, fix1, surv1 = two_test(GL2, vector(ZZ, kc2), mats2, "L''")
else:
    Z2, GL2, kc2, surv1 = identity_matrix(QQ, rho), GL, kc, surv0
    rad1, fix1 = rad0, fix0
survivors = surv1
R2 = None
fixed = None
# ---------------------------------------------------------------- transfer test (section S, Lemma S3)
# If y = v/2 lies in NS(X~), then sigma_* y lies in NS(S~_L)/tors = I_{1,7} = {sum a_i x_i / 2 : a mod 2 in C_L},
# x = (K, roots), so the pattern s_L(v) = (v . sigma^* x_i / 2 mod 2)_i lies in the glue code C_L.  C_L is a
# self-dual even code of length 8 and contains the patterns p_L(y) = (y . sigma^* x_i mod 2)_i of all y in L'.
def transfer_subspace(Gm, Zb, label):
    """Subspace of the radical mod 2 of the lattice with basis Zb (rows, in L' coordinates) that passes the
    transfer test for every admissible structure (C_L replaced by the dual of the span of the patterns)."""
    F2 = GF(2)
    Rad = Gm.change_ring(F2).left_kernel()
    W = Rad
    dims = []
    for Xc in transfer_data:
        P = (Zb * GL * Xc.transpose())                 # pairings of basis vectors with sigma^* x_i
        Pm = P.apply_map(lambda x: ZZ(x) % 2).change_ring(F2)
        Cp = Pm.row_space()                            # patterns of L'
        dims.append(Cp.dimension())
        Cperp = Cp.complement() if Cp.dimension() < 8 else (F2^8).subspace([])
        # C_L = C_L^perp is contained in Cp^perp; condition: s_L(v) in Cp^perp, i.e. s_L(v) . c = 0 for c in Cp
        # s_L is linear on the radical: s_L(v) = (v . sigma^* x_i / 2) mod 2, computed on a basis of W
        Bw = W.basis_matrix()
        if Bw.nrows() == 0:
            break
        Sv = matrix(F2, [[ZZ((vector(ZZ, [ZZ(a) for a in w]) * Zb * GL * Xc.row(i)) / 2) % 2 for i in range(8)]
                         for w in Bw.rows()])
        # want combinations u of rows of Bw with (u Sv) . c = 0 for all c in Cp
        cond = Sv * Cp.basis_matrix().transpose() if Cp.dimension() else matrix(F2, Bw.nrows(), 0)
        ker = cond.left_kernel()
        W = (F2^Gm.nrows()).subspace([u * Bw for u in ker.basis()]) if ker.dimension() else (F2^Gm.nrows()).subspace([])
    print(f'  [{label}] transfer test: pattern-code dimensions {sorted(set(dims))}; radical {Rad.dimension()} -> {W.dimension()}')
    return W


Wt = transfer_subspace(GL, identity_matrix(ZZ, rho), "L'")
Wfix = Wt
for Am in AG + AGal:
    Wfix = Wfix.intersection((Am - 1).change_ring(GF(2)).left_kernel())
surv_t = []
if HAS_SIGNS and Wfix.dimension() <= 22:
    for v in Wfix:
        if v == 0:
            continue
        w = vector(ZZ, [ZZ(x) for x in v])
        if (w * GL * w + 2 * (kc * GL * w)) % 8 == 0:
            surv_t.append(w)
print(f"  [L'] after transfer test: G~-fixed {Wfix.dimension()}, passing Wu {len(surv_t)}")
transfer_dim = int(Wt.dimension()); transfer_fixed = int(Wfix.dimension()); transfer_surv = len(surv_t)

# ---------------------------------------------------------------- odd primes
odd = {int(p): int(e) for p, e in factor(det) if p != 2}
print('  odd part of det:', odd)

# ---------------------------------------------------------------- Galois-invariant part
# row vectors v with v A = v for every Galois generator A (A acts on row vectors)
Inv = matrix(ZZ, rho, 0)
for A in AGal:
    Inv = Inv.augment(A - 1)
Kinv = Inv.left_kernel() if Inv.ncols() else ZZ^rho
Bi = Kinv.basis_matrix()                                 # saturated: kernel over Z
Ginv = Bi * GL * Bi.transpose()
print('  Galois-invariant part: rank', Bi.nrows(), 'det', Ginv.det(), '=', factor(Ginv.det()))
# Galois orbits of the generators (Q-irreducible known curves) in the coordinates of the invariant basis
parent = list(range(N))
def _find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
for P in perms_Gal:
    for i in range(N):
        a, b = _find(i), _find(P[i])
        if a != b:
            parent[a] = b
orbs = {}
for i in range(N):
    orbs.setdefault(_find(i), []).append(i)
orbit_classes = []
Biq = Bi.change_ring(QQ)
for O in sorted(orbs.values()):
    v = sum(coords.row(j) for j in O)
    c = Biq.solve_left(vector(QQ, v))
    assert all(x in ZZ for x in c)
    g0 = meta[O[0]]
    lab = (f"nodes over triple {g0['triple']}" if g0['kind'] == 'node'
           else (f"branch components over {g0['eq']}" if g0.get('branch') is not None
                 else f"components over {g0['eq']}"))
    orbit_classes.append({'label': lab, 'size': len(O), 'coords': [int(x) for x in c],
                          'K_deg': int(kc * GL * v), 'self': int(v * GL * v)})
kinv = Biq.solve_left(vector(QQ, kc))
assert all(x in ZZ for x in kinv)
out = {'name': NAME, 'rank': int(rho), 'det': str(det), 'det_factor': str(factor(det)),
       'radical_dim_mod2': int(rad0), 'fixed_dim': int(fix0),
       'glue': glue_report, 'det_enlarged': str(GL2.det()),
       'radical_dim_mod2_enlarged': int(rad1), 'fixed_dim_enlarged': int(fix1),
       'wu_survivors_enlarged': [[int(x) for x in w] for w in survivors],
       'transfer_radical_dim': transfer_dim, 'transfer_fixed_dim': transfer_fixed,
       'transfer_wu_survivors': transfer_surv,
       'enlarged_basis_in_Lprime': [[str(x) for x in r] for r in Z2.rows()],
       'K': [int(x) for x in kc], 'gram': [[int(x) for x in r] for r in GL.rows()],
       'invariant_basis': [[int(x) for x in r] for r in Bi.rows()],
       'invariant_gram': [[int(x) for x in r] for r in Ginv.rows()],
       'invariant_det': str(Ginv.det()),
       'invariant_K': [int(x) for x in kinv], 'orbit_classes': orbit_classes,
       'basis_in_generators': [{str(j): int(u) for j, u in U.row(i).dict().items()} for i in range(rho)],
       'note': 'basis_in_generators: basis vector i = sum_j u_j * generator j (j = N means K)'}
json.dump(out, open(os.path.join(HERE, f'sat_{PREFIX}_{NAME}.json'), 'w'))
