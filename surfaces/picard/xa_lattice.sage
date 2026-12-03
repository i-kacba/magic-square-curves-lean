# Explicit curves on the minimal resolution of a seven-square surface X_A and their
# intersection matrix (REPORT.md, section L).
#
# Generators:
#   * the 8t node curves N_{p,eps} (p a triple point of A, eps = signs of x_d, d not in T_p,
#     modulo the global sign);
#   * every component of the preimage of C, for C in a list of plane curves: lines through two
#     crossing points of the nine cell lines (no branch line of A), the split conics of
#     split_curves.json whose six-cell set lies in A.
# For C, W_C = {T even in A : f_T restricted to C is a constant times a square}; there are
# n = |W_C| components Gamma_psi, psi a character of W_C, and
#     Gamma_psi = (1/n) sum_{T in W_C} e_T psi(T) Delta_T(C),
#     Delta_T(C) = pi_T^*(C+_T - C-_T)  (T != 0),  Delta_0(C) = pi^* Cbar,
# where C+-_T = {y_T = +- s_T} on W_T = Xtilde / ker chi_T, s_T = sqrt(c_T) G_T the canonical
# square root of f_T on C, and e_T = +-1 fixes the labelling (computed at a sample point).
# Pieces are orthogonal; pull-back from W_T multiplies the form by 32, from Yhat by 64:
#   Delta_0(C).Delta_0(C') = 64 (Cbar.Cbar')_Yhat,
#   Delta_T(C).Delta_T(C') = 32 (delta_C . delta_C')_{W_T},
# and (delta_C . delta_C')_{W_T} is computed by the local rules of Lemma K3 (generalised to
# W_T, the double cover of Yhat branched along D_T); pairs with an intersection point not
# covered by the rules are flagged and dropped.  Node curves (Lemma L2):
#   Gamma_psi . N_{p,eps} = (4/n) sum_{T in W_C, T n T_p = 0} e_T psi(T) sigma_eps(T) sign_T(C,p)
# if C passes through p, else 0.
#
# Usage: sage xa_lattice.sage NAME   (NAME in 7a..7h)  -> xa_<NAME>.json
import json, os, sys, time
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
from grid import CELLS, POINTS, TRIPLES, load_configurations, bremner_label

NAME = sys.argv[1]
A = sorted(load_configurations()[NAME])
Aset = set(A)
R.<m, S, D> = QQ[]
B.<t0, t1> = QQ[]
LF = [m + i*S + j*D for (i, j) in CELLS]
TRIP = [t for t in TRIPLES if t <= Aset]                 # triple points of A (cell sets)
PT_OF = {}
for p, cells in POINTS.items():
    PT_OF[frozenset(cells)] = vector(QQ, p)
TRIP_PT = {t: PT_OF[t] for t in TRIP}
EVEN = [frozenset(s) for k in (2, 4, 6) for s in combinations(A, k)]
EMPTY = frozenset()
t_start = time.time()


def coeffs(F):
    return vector(QQ, [F.monomial_coefficient(v) for v in (m, S, D)])


def prop(u, v):
    return all(u[i] * v[j] == u[j] * v[i] for i in range(3) for j in range(3))


def parametrize(F):
    if F.degree() == 1:
        a = coeffs(F)
        K = matrix(QQ, [a]).right_kernel().basis()
        return [K[0][k] * t0 + K[1][k] * t1 for k in range(3)]
    P0 = None
    for p in POINTS:
        if F(*p) == 0:
            P0 = vector(QQ, p)
            break
    basis = [vector(QQ, v) for v in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    for a, b in combinations(basis, 2):
        if matrix([P0, a, b]).det() != 0:
            Av, Bv = a, b
            break
    X = [Av[k] * t0 + Bv[k] * t1 for k in range(3)]
    V.<s> = B[]
    expr = F(*[P0[k] + s * X[k] for k in range(3)])
    c1 = expr[1]; c2 = expr[2]
    return [c2 * P0[k] - c1 * X[k] for k in range(3)]


class Curve:
    def __init__(self, F, label):
        self.F = F
        self.label = label
        self.e = F.degree()
        self.phi = parametrize(F)
        self.lc = {c: LF[c](*self.phi) for c in A}
        # parity vectors over Q-irreducible factors
        facs = {}
        for c in A:
            for g, mult in self.lc[c].factor():
                facs.setdefault(g, {})[c] = mult
        self.facs = facs
        W = [EMPTY]
        for T in EVEN:
            if all(sum(d.get(c, 0) for c in T) % 2 == 0 for d in facs.values()):
                W.append(T)
        self.W = W
        self.n = len(W)
        # canonical square roots s_T = sqrt(c_T) G_T
        self.c = {}
        self.G = {}
        for T in W:
            if not T:
                self.c[T] = QQ(1); self.G[T] = B(1); continue
            Fp = prod(self.lc[c] for c in T)
            fac = Fp.factor()
            G = prod(g^(mult // 2) for g, mult in fac)
            cT = QQ(Fp / G^2)
            self.c[T] = cT
            self.G[T] = G
        self.sqc = {T: QQbar(self.c[T]).sqrt() for T in W}
        # labelling signs e_T at a sample point
        for tt in range(1, 50):
            pt = (QQ(tt), QQ(1))
            if all(self.lc[c](*pt) != 0 for c in A):
                break
        xs = {c: QQbar(self.lc[c](*pt)).sqrt() for c in A}
        self.e_sign = {}
        for T in W:
            val = self.sqc[T] * self.G[T](*pt) / prod([xs[c] for c in T], QQbar(1))
            assert val in (1, -1)
            self.e_sign[T] = ZZ(val)
        # characters of W as functions T -> +-1: basis of W over F2
        basis = []
        span = {EMPTY}
        for T in W:
            if T not in span:
                basis.append(T)
                span |= {s.symmetric_difference(T) for s in span}
        assert len(span) == self.n
        self.basis = basis
        # express each T in W in the basis
        coord = {EMPTY: ()}
        for k in range(len(basis)):
            pass
        rep = {}
        for bits in range(2^len(basis)):
            T = EMPTY
            for k in range(len(basis)):
                if bits >> k & 1:
                    T = T.symmetric_difference(basis[k])
            rep[T] = bits
        self.rep = rep
        # components: psi indexed by bit masks (psi(basis_k) = -1 iff bit k set)
        self.comps = list(range(2^len(basis)))
        # triple points of A on C
        self.trip_on = [t for t in TRIP if F(*TRIP_PT[t]) == 0]

    def psi(self, comp, T):
        return -1 if popcount(comp & self.rep[T]) % 2 else 1

    def y(self, T, x, loc=None):
        """value of the canonical square root s_T at the point x (QQbar vector), normalised:
        phi(tt) = lam * x and f_T(phi) = lam^|T| f_T(x), so s_T(tt) / lam^(|T|/2)."""
        tt, lam = loc if loc is not None else self.locate(x)
        return self.sqc[T] * self.G[T](*tt) / lam^(len(T) // 2)

    def locate(self, x):
        U.<z> = QQbar[]
        g = None
        for i, j in ((0, 1), (0, 2), (1, 2)):
            h = U(self.phi[i](z, 1)) * x[j] - U(self.phi[j](z, 1)) * x[i]
            g = h if g is None else g.gcd(h)
        sols = []
        if g is not None and g.degree() > 0:
            sols = [(r, QQbar(1)) for r in g.roots(multiplicities=False)]
        ph_inf = vector(QQbar, [self.phi[k](1, 0) for k in range(3)])
        if ph_inf != 0 and prop(ph_inf, x):
            sols.append((QQbar(1), QQbar(0)))
        assert len(sols) == 1, (self.label, x, sols)
        tt = sols[0]
        val = vector(QQbar, [self.phi[k](*tt) for k in range(3)])
        k0 = [k for k in range(3) if x[k] != 0][0]
        return tt, val[k0] / x[k0]


def popcount(v):
    return bin(int(v)).count('1')


def tangent(F, x):
    return vector(QQbar, [F.derivative(v)(*x) for v in (m, S, D)])


def roots_P1(Fb):
    U.<z> = QQbar[]
    f = U(Fb(z, 1))
    out = [((r, QQbar(1)), e) for r, e in f.roots()]
    if Fb.degree() > f.degree():
        out.append(((QQbar(1), QQbar(0)), Fb.degree() - f.degree()))
    return out


def lines_through(x):
    return [c for c in range(9) if LF[c](*x) == 0]


def delta_self(C, T):
    """(delta^T_C)^2 on W_T = 2 Cbar^2 - 2 Cbar.B_T (canonical resolution base)."""
    Tset = set(T)
    s = C.e^2 - len(C.trip_on)
    # double points of A (crossings of exactly two lines of A) with both lines in T, on C
    for cells, p in PT_OF.items():
        cA = [c for c in cells if c in Aset]
        if len(cA) == 2 and set(cA) <= Tset and C.F(*p) == 0:
            s -= 1
    # Cbar . B_T: intersections of C with lines of T away from crossing points of A
    b = 0
    for c in T:
        cr = 0
        for cells, p in PT_OF.items():
            cA = [d for d in cells if d in Aset]
            if c in cells and len(cA) >= 2 and C.F(*p) == 0:
                cr += 1
        b += C.e - cr
    return 2 * s - 2 * b


def pair_data(C, Cp):
    """For T in W_C n W_C' (T != 0): delta_C . delta_C' on W_T; flags."""
    common = [T for T in C.W if T and T in Cp.W]
    res = {T: 0 for T in common}
    flags = set()
    if not common:
        return res, flags
    Fd = Cp.F(*C.phi)
    for (tt, mult) in roots_P1(Fd):
        x = vector(QQbar, [C.phi[k](*tt) for k in range(3)])
        k0 = [k for k in range(3) if x[k] != 0][0]
        x = x / x[k0]
        onA = [c for c in lines_through(x) if c in Aset]
        same_dir = prop(tangent(C.F, x), tangent(Cp.F, x))
        is_trip = len(onA) == 3
        locC = None
        locP = None
        for T in common:
            onT = [c for c in onA if c in T]
            blown = is_trip or len(onT) == 2
            if blown:
                if same_dir:
                    flags.add(T)
                continue
            if len(onT) == 1:
                flags.add(T)
                continue
            if locC is None:
                locC = C.locate(x)
                locP = Cp.locate(x)
            r = C.y(T, x, locC) / Cp.y(T, x, locP)
            assert r in (1, -1), r
            res[T] += 2 * mult * ZZ(r)
    return res, flags


def cbar_dot(C, Cp):
    return C.e * Cp.e - len(set(C.trip_on) & set(Cp.trip_on))


# ------------------------------------------------------------------ curves
curves = []
seen = set()
pts = sorted(POINTS)
for P, Q in combinations(pts, 2):
    ln = vector(ZZ, P).cross_product(vector(ZZ, Q))
    ln = ln / gcd(list(ln))
    F = R(ln[0] * m + ln[1] * S + ln[2] * D)
    F = F / F.lc()
    if F in seen:
        continue
    seen.add(F)
    if any(prop(coeffs(F), coeffs(LF[c])) for c in A):
        continue          # branch line of A
    curves.append(Curve(F, str(F)))
sc = json.load(open(os.path.join(HERE, 'split_curves.json')))
from grid import D4, IDX


def board_map(g):
    """Linear map x -> M x of (m, S, D) with l_{g(c)}(M x) = l_c(x) (it permutes the cell lines)."""
    gij = [CELLS[g[c]] for c in range(9)]
    N = matrix(QQ, [[gij[IDX[(1, 0)]][0], gij[IDX[(0, 1)]][0]],
                    [gij[IDX[(1, 0)]][1], gij[IDX[(0, 1)]][1]]])
    return block_diagonal_matrix(matrix(QQ, [[1]]), (N.transpose()).inverse())


# split conics of every six-cell type, transported by the board symmetries to every six-subset of A
for lab, rec in sc.items():
    rep = set(rec['cells'])
    for g in D4:
        Tg = {g[c] for c in rep}
        if not Tg <= Aset:
            continue
        Mx = board_map(g)
        for cv in rec['curves']:
            if cv['type'] != 'conic':
                continue
            F = R(cv['eq'])
            Fg = R(F(*list(Mx.inverse() * vector([m, S, D]))))
            Fg = Fg / Fg.lc()
            if Fg in seen:
                continue
            seen.add(Fg)
            curves.append(Curve(Fg, str(Fg)))
print(NAME, 'cells', A, 'triple points', len(TRIP), 'curves', len(curves),
      'components', sum(C.n for C in curves), f'{time.time() - t_start:.0f}s', flush=True)

# ------------------------------------------------------------------ node curves
SQRT = {}


def sqrt_l(d, p):
    key = (d, tuple(p))
    if key not in SQRT:
        SQRT[key] = QQbar(LF[d](*p)).sqrt()
    return SQRT[key]


nodes = []        # (t, eps) with eps a tuple of signs on sorted(A - T_p), first sign +1
for t in TRIP:
    rest = sorted(Aset - t)
    for bits in range(8):
        eps = (1,) + tuple(-1 if bits >> k & 1 else 1 for k in range(3))
        nodes.append((t, dict(zip(rest, eps))))


def node_dot(C, comp, node):
    t, eps = node
    if t not in C.trip_on:
        return QQ(0)
    p = TRIP_PT[t]
    if any(prop(tangent(C.F, p), vector(QQbar, coeffs(LF[a]))) for a in t):
        raise ValueError('tangent at triple point')
    s = QQ(0)
    pv = vector(QQbar, p)
    loc = C.locate(pv)
    for T in C.W:
        if T & t:
            continue
        if not T:
            s += 1
            continue
        sg = C.y(T, pv, loc) / prod([sqrt_l(d, p) for d in T], QQbar(1))
        assert sg in (1, -1)
        sig_eps = prod(eps[d] for d in T)
        s += C.e_sign[T] * C.psi(comp, T) * sig_eps * ZZ(sg)
    return QQ(4) / C.n * s


# ------------------------------------------------------------------ Gram matrix
gens = [('node', i) for i in range(len(nodes))]
for ci, C in enumerate(curves):
    gens += [('comp', ci, k) for k in C.comps]
N = len(gens)
M = matrix(QQ, N, N)
off = {}
pos = len(nodes)
for ci, C in enumerate(curves):
    off[ci] = pos
    pos += C.n
for i in range(len(nodes)):
    M[i, i] = -2
dropped = set()
for ci, C in enumerate(curves):
    for k in C.comps:
        for i, nd in enumerate(nodes):
            try:
                v = node_dot(C, k, nd)
            except ValueError:
                dropped.add(ci)
                v = 0
            M[i, off[ci] + k] = M[off[ci] + k, i] = v
print('node block done', f'{time.time() - t_start:.0f}s', flush=True)
flagged_pairs = []
pairT = {}
for ci, C in enumerate(curves):
    # self block
    ds = {T: delta_self(C, T) for T in C.W if T}
    c2 = C.e^2 - len(C.trip_on)
    for a in C.comps:
        for b in C.comps:
            v = 64 * c2 + 32 * sum(C.psi(a, T) * C.psi(b, T) * ds[T] for T in ds)
            M[off[ci] + a, off[ci] + b] = v / C.n^2
    for cj in range(ci + 1, len(curves)):
        Cp = curves[cj]
        res, flags = pair_data(C, Cp)
        pairT[(ci, cj)] = res
        if flags:
            flagged_pairs.append((ci, cj, len(flags)))
            dropped.add(cj)
        cc = cbar_dot(C, Cp)
        for a in C.comps:
            for b in Cp.comps:
                v = 64 * cc + 32 * sum(C.e_sign[T] * C.psi(a, T) * Cp.e_sign[T] * Cp.psi(b, T) * res[T]
                                       for T in res)
                M[off[ci] + a, off[cj] + b] = M[off[cj] + b, off[ci] + a] = v / (C.n * Cp.n)
    if ci % 10 == 0:
        print('curve', ci, f'{time.time() - t_start:.0f}s', flush=True)
# diagnostic: rank of the delta^T Gram matrix for every character T (curves only, no node curves)
diag = {}
for T in EVEN:
    idx = [ci for ci, C in enumerate(curves) if T in C.W and ci not in dropped]
    if not idx:
        diag[','.join(map(str, sorted(T)))] = 0
        continue
    G = matrix(QQ, len(idx), len(idx))
    for a, ci in enumerate(idx):
        G[a, a] = delta_self(curves[ci], T)
        for b in range(a + 1, len(idx)):
            cj = idx[b]
            v = pairT[(ci, cj)][T]
            G[a, b] = G[b, a] = curves[ci].e_sign[T] * curves[cj].e_sign[T] * v
    diag[','.join(map(str, sorted(T)))] = int(G.rank())
trip_sets = TRIP
def expected(T):
    k0 = sum(1 for t in trip_sets if not (t & T))
    k3 = sum(1 for t in trip_sets if t <= T)
    if len(T) == 4:
        return 1 - k3
    if len(T) == 6:
        return None
    return 0
short = {}
for T in EVEN:
    key = ','.join(map(str, sorted(T)))
    e = expected(T)
    if len(T) == 4 and diag[key] < e:
        short[key] = (diag[key], e)
    if len(T) == 6:
        short.setdefault('six:' + key, (diag[key], bremner_label(set(T))))
print('per-character ranks (|T| = 4 deficits and all |T| = 6):', short)
nonint = [(i, j) for i in range(N) for j in range(N) if M[i, j] not in ZZ]
print('non-integral entries:', len(nonint), 'flagged pairs:', len(flagged_pairs), 'dropped curves:', len(dropped))
keep = list(range(len(nodes))) + [off[ci] + k for ci, C in enumerate(curves) if ci not in dropped for k in C.comps]
Mk = M.matrix_from_rows_and_columns(keep, keep)
rk = Mk.rank()
print(NAME, 'rank of certified Gram matrix:', rk, f'{time.time() - t_start:.0f}s')
out = {'name': NAME, 'cells': A, 'rank': int(rk), 'n_nodes': len(nodes),
       'curves': [{'eq': C.label, 'n_components': int(C.n), 'W': [sorted(T) for T in C.W],
                   'sqrt_c': {','.join(map(str, sorted(T))): str(C.c[T]) for T in C.W if T},
                   'dropped': ci in dropped} for ci, C in enumerate(curves)],
       'non_integral_entries': len(nonint), 'flagged_pairs': flagged_pairs}
# Galois data for every kept generator (REPORT.md, Proposition L4):
#   node (t, eps): sigma flips eps_d by the sign of sigma(sqrt(l_d(p))), then renormalise;
#   component (C, psi): sigma multiplies psi by T -> sigma(sqrt(c_T))/sqrt(c_T) on the basis of W_C.
def sqf(x):
    x = QQ(x)
    return int(ZZ(x.numerator() * x.denominator()).squarefree_part())
meta = []
for i in keep:
    g = gens[i]
    if g[0] == 'node':
        t, eps = nodes[g[1]]
        p = TRIP_PT[t]
        meta.append({'kind': 'node', 'triple': sorted(int(c) for c in t),
                     'eps': {str(d): int(v) for d, v in eps.items()},
                     'sqf_l': {str(d): sqf(LF[d](*p)) for d in eps}})
    else:
        ci, k = g[1], g[2]
        C = curves[ci]
        meta.append({'kind': 'comp', 'curve': int(ci), 'eq': C.label, 'mask': int(k),
                     'deg': int(C.e), 'n': int(C.n),
                     'basis_c': [sqf(C.c[T]) for T in C.basis]})
json.dump(meta, open(os.path.join(HERE, f'xa_{NAME}_gens.json'), 'w'))

# integer Gram matrix as JSON too (rows/columns in the order of xa_<NAME>_gens.json)
json.dump([[int(v) for v in row] for row in Mk], open(os.path.join(HERE, f'xa_{NAME}_gram.json'), 'w'))
json.dump(out, open(os.path.join(HERE, f'xa_{NAME}.json'), 'w'), indent=1, default=str)
