# Split curves on the eight-line double planes Oct_A: w^2 = f_A = prod_{c in A} l_c (|A| = 8),
# their Gram matrix on the minimal resolution, and their decomposition under the symmetries of A.
# (NINE.md, Lemma N2.)
#
#   * candidates: lines through two of the 20 crossing points, conics through five of them;
#     split iff f_A(phi(t)) = c g(t)^2;
#   * rules (as Lemma K3, branch curve of degree 8, y of weight 4): for C passing only through
#     double points of A (transversally) and otherwise tangent to the lines,
#       delta_C^2 = 2 Cbar^2 - 2 Cbar.B,  Cbar^2 = e^2 - #(double points of A on C),
#       Cbar.B = 8e - 2 #(double points of A on C);
#     delta_C.delta_D = sum over x in C n D of: 2 i_x (y_C(x)/y_D(x)) if x is on no line of A;
#       0 if x is a crossing point of A where C, D have different tangents; otherwise flagged.
#     Curves through a triple point of A are skipped (they need a tangency there).
#   * symmetries: g in Stab(A) (linear in (m:S:D), lifted by w -> w) maps delta_C to
#     +- delta_{gC}; the sign compares y_C(g^{-1} x) with y_{gC}(x) at a sample point.
#     Isotypic ranks: rank of the Gram matrix on the image of the projector
#     P_chi = (1/|G|) sum_g chi(g) g.
# Usage: sage octic_split.sage   -> octic_split.json
import json, os, sys
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
from grid import CELLS, POINTS, TRIPLES, IDX, D4, load_configurations

R.<m, S, D> = QQ[]
B.<t0, t1> = QQ[]
LF = [m + i*S + j*D for (i, j) in CELLS]
PTS = sorted(POINTS)
conf = load_configurations()


def coeffs(F):
    return vector(QQ, [F.monomial_coefficient(v) for v in (m, S, D)])


def prop(u, v):
    return all(u[i] * v[j] == u[j] * v[i] for i in range(3) for j in range(3))


def tangent(F, x):
    return vector(QQbar, [F.derivative(v)(*x) for v in (m, S, D)])


def conic_through(points):
    mons = [m^2, S^2, D^2, m*S, m*D, S*D]
    M = matrix(QQ, [[mo(*p) for mo in mons] for p in points])
    K = M.right_kernel()
    if K.dimension() != 1:
        return None
    v = K.basis()[0]
    return sum(a * mo for a, mo in zip(v, mons))


def parametrize(F):
    if F.degree() == 1:
        K = matrix(QQ, [coeffs(F)]).right_kernel().basis()
        return [K[0][k] * t0 + K[1][k] * t1 for k in range(3)]
    P0 = next(vector(QQ, p) for p in PTS if F(*p) == 0)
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


def roots_P1(Fb):
    U.<z> = QQbar[]
    f = U(Fb(z, 1))
    out = [((r, QQbar(1)), e) for r, e in f.roots()]
    if Fb.degree() > f.degree():
        out.append(((QQbar(1), QQbar(0)), Fb.degree() - f.degree()))
    return out


class Split:
    def __init__(self, F, A):
        self.F = F
        self.e = F.degree()
        self.phi = parametrize(F)
        Fp = prod(LF[c](*self.phi) for c in A)
        fac = Fp.factor()
        self.ok = all(e % 2 == 0 for _, e in fac)
        if not self.ok:
            return
        self.G = prod(g^(e // 2) for g, e in fac)
        self.c = QQ(Fp / self.G^2)
        self.sqc = QQbar(self.c).sqrt()

    def locate(self, x):
        U.<z> = QQbar[]
        g = None
        for i, j in ((0, 1), (0, 2), (1, 2)):
            h = U(self.phi[i](z, 1)) * x[j] - U(self.phi[j](z, 1)) * x[i]
            g = h if g is None else g.gcd(h)
        sols = [(r, QQbar(1)) for r in g.roots(multiplicities=False)] if g.degree() > 0 else []
        ph = vector(QQbar, [self.phi[k](1, 0) for k in range(3)])
        if ph != 0 and prop(ph, x):
            sols.append((QQbar(1), QQbar(0)))
        assert len(sols) == 1
        tt = sols[0]
        val = vector(QQbar, [self.phi[k](*tt) for k in range(3)])
        k0 = next(k for k in range(3) if x[k] != 0)
        return tt, val[k0] / x[k0]

    def y(self, x):
        tt, lam = self.locate(x)
        return self.sqc * self.G(*tt) / lam^4


def stab_matrices(A):
    """Linear maps of (m, S, D) induced by board symmetries g with g(A) = A."""
    out = []
    for g in D4:
        if {g[c] for c in A} != set(A):
            continue
        # cell (i,j) -> g(cell) = (i',j') is induced by a linear map M on (i,j); act on (S,D)
        # so that l_{g c}(M x) = l_c(x): l_c(x) = m + i S + j D.
        ij = [CELLS[c] for c in range(9)]
        gij = [CELLS[g[c]] for c in range(9)]
        # find 2x2 N with (i',j') = N (i,j)
        N = matrix(QQ, [[gij[IDX[(1, 0)]][0], gij[IDX[(0, 1)]][0]],
                        [gij[IDX[(1, 0)]][1], gij[IDX[(0, 1)]][1]]])
        # l_{gc}(x) = m + (N v_c).(S,D) = m + v_c . (N^T (S,D)); want map x -> x' with
        # l_{gc}(x') = l_c(x): (S', D') = (N^T)^{-1} (S, D)
        Mi = (N.transpose()).inverse()
        M = block_diagonal_matrix(matrix(QQ, [[1]]), Mi)
        out.append((g, M))
    return out


result = {}
for name in ('8a', '8b', '8c'):
    A = sorted(conf[name])
    Aset = set(A)
    trip = [t for t in TRIPLES if t <= Aset]
    trip_pts = [vector(QQ, p) for p, c in POINTS.items() if frozenset(c) in trip or len(set(c) & Aset) == 3]
    dbl_pts = [vector(QQ, p) for p, c in POINTS.items() if len(set(c) & Aset) == 2]
    cands = {}
    for P, Q in combinations(PTS, 2):
        ln = vector(ZZ, P).cross_product(vector(ZZ, Q))
        F = R(ln[0] * m + ln[1] * S + ln[2] * D)
        F = F / F.lc()
        if any(prop(coeffs(F), coeffs(LF[c])) for c in A):
            continue
        cands[F] = None
    for five in combinations(PTS, 5):
        C = conic_through(five)
        if C is None:
            continue
        C = C / C.lc()
        fac = C.factor()
        if len(fac) > 1 or fac[0][1] > 1:
            continue
        cands[C] = None
    curves = []
    for F in cands:
        if any(F(*p) == 0 for p in trip_pts):
            continue
        sp = Split(F, A)
        if sp.ok:
            curves.append(sp)
    n = len(curves)
    print(name, 'split curves (avoiding triple points of A):', n, flush=True)
    M = matrix(QQ, n, n)
    flags = set()
    for a, C in enumerate(curves):
        nd = sum(1 for p in dbl_pts if C.F(*p) == 0)
        M[a, a] = 2 * (C.e^2 - nd) - 2 * (8 * C.e - 2 * nd)
        for b in range(a + 1, n):
            Dd = curves[b]
            v = 0
            for (tt, mult) in roots_P1(Dd.F(*C.phi)):
                x = vector(QQbar, [C.phi[k](*tt) for k in range(3)])
                k0 = next(k for k in range(3) if x[k] != 0)
                x = x / x[k0]
                on = [c for c in A if LF[c](*x) == 0]
                if not on:
                    r = C.y(x) / Dd.y(x)
                    assert r in (1, -1)
                    v += 2 * mult * ZZ(r)
                elif len(on) >= 2 and not prop(tangent(C.F, x), tangent(Dd.F, x)):
                    pass
                else:
                    flags.add(b)
            M[a, b] = M[b, a] = v
    good = [i for i in range(n) if i not in flags]
    Mg = M.matrix_from_rows_and_columns(good, good)
    rk = Mg.rank()
    print(name, 'flagged', len(flags), 'certified rank', rk, 'neg semidef',
          (-Mg).is_positive_semidefinite(), flush=True)
    # symmetry action on the good curves: signed permutation
    stabs = stab_matrices(A)
    idx = {curves[i].F: i for i in good}
    acts = []
    complete = True
    for g, Mx in stabs:
        perm = []
        for i in good:
            C = curves[i]
            Fg = C.F(*list(Mx.inverse() * vector([m, S, D])))
            Fg = R(Fg) / R(Fg).lc()
            if Fg not in idx:
                complete = False
                perm.append(None)
                continue
            j = idx[Fg]
            Cg = curves[j]
            # sample point on Cg: x = Mx * x0 with x0 on C
            for tt in range(1, 40):
                x0 = vector(QQbar, [C.phi[k](QQ(tt), 1) for k in range(3)])
                if all(LF[c](*x0) != 0 for c in A):
                    break
            x = Mx.change_ring(QQbar) * x0
            # g~ maps (x0, y) to (M x0, y): the image of C+ is Cg^{sign}
            sgn = C.y(x0) / Cg.y(x)
            # weights: y has weight 4; lam-normalisation inside y() handles the scaling
            assert sgn in (1, -1)
            perm.append((good.index(j), ZZ(sgn)))
        acts.append((g, perm))
    iso = {}
    if complete:
        # characters of Stab(A): for 8a, 8b the group has order 2; for 8c use the Klein subgroup
        # of sign changes of S and D together with the full group's 1-dim characters
        Gmats = []
        for g, perm in acts:
            P = matrix(QQ, len(good), len(good))
            for col, (row, s) in enumerate(perm):
                P[row, col] = s
            Gmats.append(P)
        # sanity: Gram invariant
        for P in Gmats:
            assert P.transpose() * Mg * P == Mg
        # isotypic ranks for the abelian subgroup of diagonal sign changes (8c) or the whole group
        if name == '8c':
            sub = [(g, P) for (g, perm), P in zip(acts, Gmats)
                   if g in [tuple(D4_el) for D4_el in D4] and True]
            # keep only (i,j)->(+-i,+-j)
            sub = [(g, P) for (g, perm), P in zip(acts, Gmats)
                   if all(abs(CELLS[g[c]][0]) == abs(CELLS[c][0]) and abs(CELLS[g[c]][1]) == abs(CELLS[c][1]) for c in range(9))]
            def char(g, chi):
                si = CELLS[g[IDX[(1, 0)]]][0]      # sign on S
                sj = CELLS[g[IDX[(0, 1)]]][1]      # sign on D
                return (si if chi[0] else 1) * (sj if chi[1] else 1)
            chis = [(0, 0), (1, 0), (0, 1), (1, 1)]
        else:
            sub = list(zip([g for g, _ in acts], Gmats))
            def char(g, chi):
                return 1 if (chi == 0 or g == tuple(range(9))) else -1
            chis = [0, 1]
        for chi in chis:
            Pr = sum(char(g, chi) * P for g, P in sub) / len(sub)
            Vimg = Pr.column_space()
            if Vimg.dimension() == 0:
                iso[str(chi)] = 0
                continue
            Bm = Vimg.basis_matrix()
            iso[str(chi)] = int((Bm * Mg * Bm.transpose()).rank())
        print(name, 'isotypic ranks', iso, flush=True)
    result[name] = {'curves': [str(curves[i].F) for i in good],
                    'sqrt_c': [str(ZZ(curves[i].c.numerator() * curves[i].c.denominator()).squarefree_part()) for i in good],
                    'gram': [[int(v) for v in row] for row in Mg], 'rank': int(rk),
                    'isotypic_ranks': iso}
json.dump(result, open(os.path.join(HERE, 'octic_split.json'), 'w'), indent=1, default=int)
