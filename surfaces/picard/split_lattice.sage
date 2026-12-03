# Gram matrix of the anti-invariant classes delta_C = C+ - C- of the split curves
# found by split_curves.sage, on the K3 surface Ytilde_T (minimal resolution of
# y^2 = f_T).  REPORT.md, Lemma K3 (intersection rules):
#   delta_C . delta_C = -2 (Cbar^2 + 4),  Cbar^2 = e^2 - sum of mult^2 over the
#       points blown up in the canonical resolution (crossing points of T on C;
#       a triple point of T where C is tangent to one of its lines counts twice);
#   delta_C . delta_D = sum over x in C n D of loc_x, where
#     x not on any line of T:   loc_x = 2 i_x(C,D) * (y_C(x) / y_D(x)),  y = the
#                               y-coordinate of the chosen sheet over x (= +-1 ratio);
#     x a crossing point of T where C, D have different tangents: loc_x = 0;
#     anything else: flagged (not used).
# All computations exact (QQbar).
import json, os, sys
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
from grid import CELLS, ROMAN, POINTS, triples_in

R.<m, S, D> = QQ[]
B.<t0, t1> = QQ[]
LF = [m + i*S + j*D for (i, j) in CELLS]
data = json.load(open(os.path.join(HERE, 'split_curves.json')))


def parametrize(eq):
    """Homogeneous parametrisation (binary forms in t0, t1) of a line or smooth conic over Q."""
    F = R(eq)
    if F.degree() == 1:
        a = vector(QQ, [F.monomial_coefficient(v) for v in (m, S, D)])
        K = matrix(QQ, [a]).right_kernel().basis()
        return [K[0][k] * t0 + K[1][k] * t1 for k in range(3)]
    # conic: find a rational point among crossing points
    P0 = None
    for p in POINTS:
        if F(*p) == 0:
            P0 = vector(QQ, p)
            break
    assert P0 is not None
    basis = [vector(QQ, v) for v in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    for a, b in combinations(basis, 2):
        if matrix([P0, a, b]).det() != 0:
            A, Bv = a, b
            break
    X = [A[k] * t0 + Bv[k] * t1 for k in range(3)]
    V.<s> = B[]
    expr = F(*[P0[k] * 1 + s * X[k] for k in range(3)])
    c1 = expr[1]; c2 = expr[2]
    return [c2 * P0[k] - c1 * X[k] for k in range(3)]


def sqrt_part(phi, T):
    """f_T(phi) = c * G^2; return (c, G)."""
    Fp = prod(LF[c](*phi) for c in T)
    fac = Fp.factor()
    G = B(1)
    for g, e in fac:
        assert e % 2 == 0
        G *= g^(e // 2)
    c = Fp / G^2
    assert c in QQ
    return QQ(c), G


def roots_P1(F):
    """Roots (with multiplicity) of a binary form F(t0,t1) over QQbar, as (a0, a1)."""
    out = []
    d = F.degree()
    U.<z> = QQbar[]
    f = U(F(z, 1)) if F != 0 else None
    for r, e in f.roots():
        out.append(((r, QQbar(1)), e))
    inf = d - f.degree()
    if inf > 0:
        out.append(((QQbar(1), QQbar(0)), inf))
    return out


def tangent_line(eq, x):
    F = R(eq)
    return vector(QQbar, [F.derivative(v)(*x) for v in (m, S, D)])


def proportional(u, v):
    return all(u[i] * v[j] == u[j] * v[i] for i in range(3) for j in range(3))


class Split:
    def __init__(self, rec, T):
        self.eq = rec['eq']
        self.F = R(rec['eq'])
        self.e = self.F.degree()
        self.phi = parametrize(rec['eq'])
        self.c, self.G = sqrt_part(self.phi, T)
        self.sqc = QQbar(self.c).sqrt()

    def locate(self, x):
        """(t0:t1) with phi = lam * x; returns (tt, lam)."""
        # common roots of the 2x2 minors phi_i x_j - phi_j x_i
        U.<z> = QQbar[]
        cands = []
        for tt in [None]:
            pass
        polys = []
        for i, j in ((0, 1), (0, 2), (1, 2)):
            pij = self.phi[i] * 1
            polys.append((i, j))
        # solve in the affine chart t1 = 1, then check t = infinity
        g = None
        for i, j in ((0, 1), (0, 2), (1, 2)):
            h = U(self.phi[i](z, 1)) * x[j] - U(self.phi[j](z, 1)) * x[i]
            g = h if g is None else g.gcd(h)
        sols = []
        if g is not None and g.degree() > 0:
            sols = [(r, QQbar(1)) for r in g.roots(multiplicities=False)]
        # t = infinity
        ph_inf = [self.phi[k](1, 0) for k in range(3)]
        if any(v != 0 for v in ph_inf) and proportional(vector(QQbar, ph_inf), vector(QQbar, x)):
            sols.append((QQbar(1), QQbar(0)))
        assert len(sols) == 1, (self.eq, x, sols)
        tt = sols[0]
        val = vector(QQbar, [self.phi[k](*tt) for k in range(3)])
        k0 = [k for k in range(3) if x[k] != 0][0]
        lam = val[k0] / x[k0]
        return tt, lam

    def y(self, x):
        tt, lam = self.locate(x)
        return self.sqc * self.G(*tt) / lam^3


def blowup_self(C, T):
    """Cbar^2 on the canonical resolution base Z."""
    Tset = set(T)
    s = C.e^2
    for p, cells in POINTS.items():
        on = [c for c in cells if c in Tset]
        if len(on) < 2 or C.F(*p) != 0:
            continue
        s -= 1
        if len(on) == 3:
            tl = tangent_line(C.eq, p)
            tan = [c for c in on if proportional(tl, vector(QQbar, LF[c].coefficients() and
                   [LF[c].monomial_coefficient(v) for v in (m, S, D)]))]
            if tan:
                s -= 1
    return s


def pair(C, Dd, T):
    Tset = set(T)
    loc = 0
    flags = []
    Fd = Dd.F(*C.phi)
    for (tt, mult) in roots_P1(Fd):
        x = vector(QQbar, [C.phi[k](*tt) for k in range(3)])
        k0 = [k for k in range(3) if x[k] != 0][0]
        x = x / x[k0]
        onlines = [c for c in T if LF[c](*x) == 0]
        if not onlines:
            r = C.y(x) / Dd.y(x)
            assert r in (1, -1), r
            loc += 2 * mult * ZZ(r)
        elif len(onlines) >= 2:
            if proportional(tangent_line(C.eq, x), tangent_line(Dd.eq, x)):
                flags.append(('same tangent at crossing', [str(v) for v in x]))
        else:
            flags.append(('on one branch line', [str(v) for v in x]))
    return loc, flags


out = {}
for lab in ROMAN:
    T = data[lab]['cells']
    recs = data[lab]['curves']
    if not recs:
        out[lab] = {'rank': 0, 'curves': [], 'gram': []}
        print(lab, 'no split curves')
        continue
    Cs = [Split(r, T) for r in recs]
    n = len(Cs)
    M = matrix(ZZ, n, n)
    allflags = []
    for a in range(n):
        M[a, a] = -2 * (blowup_self(Cs[a], T) + 4)
        for b in range(a + 1, n):
            v, fl = pair(Cs[a], Cs[b], T)
            M[a, b] = M[b, a] = v
            if fl:
                allflags.append((a, b, fl))
    # use only rows without flags for the certified rank
    bad = set()
    for a, b, fl in allflags:
        bad.add(b)
    good = [i for i in range(n) if i not in bad]
    Mg = M.matrix_from_rows_and_columns(good, good)
    rk = Mg.rank()
    # negative semidefinite iff all principal minors of -Mg are >= 0 (exact)
    ev_ok = (-Mg).change_ring(QQ).is_positive_semidefinite() if Mg.nrows() else True
    out[lab] = {'curves': [c.eq for c in Cs], 'sqrt_fields': [int(c.c.numerator() * c.c.denominator()) for c in Cs],
                'gram': [[int(v) for v in row] for row in M], 'flags': [(int(a), int(b), fl) for a, b, fl in allflags],
                'certified_rows': [int(i) for i in good], 'rank': int(rk), 'neg_semidef': bool(ev_ok)}
    # a basis of the certified span and its Gram determinant
    basis = []
    for i in range(len(good)):
        trial = basis + [i]
        if Mg.matrix_from_rows_and_columns(trial, trial).rank() == len(trial):
            basis.append(i)
    Gb = Mg.matrix_from_rows_and_columns(basis, basis)
    out[lab]['basis'] = [int(good[i]) for i in basis]
    out[lab]['basis_gram'] = [[int(v) for v in row] for row in Gb]
    out[lab]['basis_det'] = int(Gb.det()) if Gb.nrows() else 1
    print(f"{lab}: {n} split curves, flagged pairs {len(allflags)}, certified rank {rk}, "
          f"neg-semidef {ev_ok}, basis {[good[i] for i in basis]} det {out[lab]['basis_det']}")
    print('   Gram of basis:', Gb.rows())
json.dump(out, open(os.path.join(HERE, 'split_lattice.json'), 'w'), indent=1, default=int)
