"""Check of Carlson's sections 3-4: the differential eta_4 / omega_4 and its regularity on the resolution.

Checks, all exact:
  (1) formula (1) is the restriction of formula (2) to the chart m = 1; invariance under the order-8 group;
  (2) Lemma 3.2 along each of the nine cell lines (two different transversal coordinates s);
  (3) at each of the 8 triple points, three independent node checks:
      (a) Lemma 3.5's plane quantities o, e and nu = 4o + 3m - 4e;
      (b) the blow-up chart (R1): A = t^2, B = t^2 s^2, t-orders of the coefficients of dt^(4-k) ds^k;
      (c) the double cover (R2): nu computed directly as the xi-order of the pulled-back coefficients;
  (4) Appendix B's printed coefficients at (0:0:1).
Run: python3 -B v2_differential.py   (about 1-2 minutes).
"""
import sympy as sp

from common import CELLS, CENTRE, POLE, X, concurrence_point, coeffs_in, cross, den, ell, grid_lines, ord_at, pullback, Nt

m, S, D = X
out = []
pr = out.append

# --- (1) formula (1) vs formula (2) ------------------------------------------------------
a, b, da, db = sp.symbols("a b da db")
u0 = a * db - b * da
Q = u0**4 - a**2 * db**4 - b**2 * da**4 - 3 * (a**2 + b**2) * da**2 * db**2 + 4 * a * b * da * db * (da**2 + db**2) + 3 * da**2 * db**2
Dprod = (1 - a**2) * (1 - b**2) * (1 - (a - b) ** 2) * (1 - (a + b) ** 2)
x1 = (sp.Integer(1), a, b)
dx1 = (0, da, db)
assert sp.expand(Nt(x1, cross(x1, dx1)) - Q) == 0
assert sp.expand(den(x1) - Dprod) == 0
pr("(1) formula (1) = formula (2) restricted to m = 1: identity holds")

# invariance: S -> -S and S <-> D
dm, dS, dD = sp.symbols("dm dS dD")
xx = (m, S, D)
dxx = (dm, dS, dD)
eta = Nt(xx, cross(xx, dxx)) / den(xx)
for name, g in (("S->-S", lambda v: (v[0], -v[1], v[2])), ("S<->D", lambda v: (v[0], v[2], v[1]))):
    gx, gdx = g(xx), g(dxx)
    eta_g = Nt(gx, cross(gx, gdx)) / den(gx)
    assert sp.simplify(eta_g - eta) == 0
pr("    eta_4 is invariant under S -> -S and S <-> D (the order-8 symmetry group)")


# --- (2) Lemma 3.2 along the nine cell lines --------------------------------------------
def line_orders(c, L0, S0):
    """Orders along l_c = 0 of the coefficients C_k of df^k ds^(4-k), f = l_c/L0, s = S0/L0."""
    f, s, df, ds = sp.symbols("f s df ds")
    M = sp.Matrix([[sp.Poly(L, m, S, D).coeff_monomial(v) for v in (m, S, D)] for L in (L0, ell(c), S0)])
    assert M.det() != 0
    xp = list(M.inv() * sp.Matrix([1, f, s]))
    num, dn = pullback(xp, f, s, df, ds)
    # coeffs_in returns coefficient of df^(4-k) ds^k; reverse to index by the power of df
    cs = coeffs_in(num, df, ds)[::-1]
    return [ord_at(cs[k] / dn, f, [s]) for k in range(5)]


all_ok = True
for c in CELLS:
    for choice in range(2):
        # pick L0, S0 among the coordinates (and a sum) so that (L0, l_c, S0) is a basis
        cands = [m, S, D, m + S + 2 * D, 3 * m - S + D]
        basis = None
        for L0 in cands:
            for S0 in cands:
                Mx = sp.Matrix([[sp.Poly(L, m, S, D).coeff_monomial(v) for v in (m, S, D)] for L in (L0, ell(c), S0)])
                if Mx.det() != 0:
                    basis = (L0, S0)
                    if choice == 0:
                        break
            if basis and choice == 0:
                break
        L0, S0 = basis
        ords = line_orders(c, L0, S0)
        bound = [-(k // 2) for k in range(5)]
        ok = all(o >= bd for o, bd in zip(ords, bound))
        up = [2 * o + k if o != sp.oo else sp.oo for k, o in enumerate(ords)]
        all_ok &= ok
        pr(f"(2) cell {c}, L0={L0}, s={S0}/L0: ord_L of coeff of df^k ds^(4-k), k=0..4: {ords}; "
           f"bound {bound}; upstairs w-orders (dw^k ds^(4-k)) {up}; {'OK' if ok else 'FAIL'}")
assert all_ok
pr("    Lemma 3.2 condition holds along all nine cell lines (both choices of s)")

# --- (3) the eight triple points --------------------------------------------------------
t, s, dt, ds = sp.symbols("t s dt ds")
x1s, x2s, dx1s, dx2s = sp.symbols("xi1 xi2 dxi1 dxi2")


def chart_solve(L0, LP, LQ, A, B):
    M = sp.Matrix([[sp.Poly(L, m, S, D).coeff_monomial(v) for v in (m, S, D)] for L in (L0, LP, LQ)])
    return [sp.expand(e) for e in M.inv() * sp.Matrix([1, A, B])]


node_rows = []
for (P, Mc, Qc) in grid_lines():
    x0 = concurrence_point([P, Mc, Qc])
    e = POLE[P] + POLE[Mc] + POLE[Qc]
    # (a) Lemma 3.5 in a coordinate chart L0 = x_k = 1
    k0 = next(k for k in range(3) if x0[k] != 0)
    oth = [k for k in range(3) if k != k0]
    uu, vv, du, dv = sp.symbols("u v du dv")
    base = [sp.Rational(x0[k], x0[k0]) for k in range(3)]
    Xp = list(base)
    Xp[oth[0]] += uu
    Xp[oth[1]] += vv
    num, dn = pullback(Xp, uu, vv, du, dv)
    Pn = sp.Poly(num, uu, vv, du, dv)
    o = min(mon[0] + mon[1] for mon in Pn.monoms())
    nu_plane = 4 * o + 3 * 4 - 4 * e
    # (b) chart (R1) with L0 = l_{c0} for a cell c0 not through x0 (then t = z_P/z_{c0} is rational on V)
    c0 = next(c for c in CELLS if ell(c, x0) != 0)
    xp = chart_solve(ell(c0), ell(P), ell(Qc), t**2, t**2 * s**2)
    num, dn = pullback(xp, t, s, dt, ds)
    cs = coeffs_in(num, dt, ds)  # coefficient of dt^(4-k) ds^k
    tord = [ord_at(cc / dn, t, [s]) for cc in cs]
    # leading coefficient on E_q of the dt^4 term
    lead0 = sp.factor(sp.limit(sp.cancel(cs[0] / dn), t, 0))
    # (c) the double cover (R2)
    yP = x1s**2 - x2s**2 - 2 * x1s * x2s
    yQ = x1s**2 - x2s**2 + 2 * x1s * x2s
    yM = x1s**2 + x2s**2
    assert sp.expand(yM**2 - (yP**2 + yQ**2) / 2) == 0
    xp = chart_solve(ell(c0), ell(P), ell(Qc), yP**2, yQ**2)
    num, dn = pullback(xp, x1s, x2s, dx1s, dx2s)
    gs = coeffs_in(num, dx1s, dx2s)
    nus = []
    for g in gs:
        gq = sp.cancel(g / dn)
        n_, d_ = sp.fraction(gq)
        assert d_.subs({x1s: 0, x2s: 0}) != 0, "pole at the node"
        if sp.expand(n_) == 0:
            continue
        Pg = sp.Poly(n_, x1s, x2s)
        nus.append(min(mm[0] + mm[1] for mm in Pg.monoms()))
    nu_direct = min(nus)
    node_rows.append((x0, (P, Mc, Qc), e, o, nu_plane, tord, nu_direct, lead0))
    pr(f"(3) triple point {x0} grid line {P},{Mc},{Qc}: e={e}, o={o}, nu(Lemma 3.5)={nu_plane}; "
       f"(R1) t-orders {tord} (chart l_{c0}=1), dt^4 coeff on E_q = {lead0}; (R2) nu direct = {nu_direct} (orders {nus})")
    assert nu_plane == 4 and nu_direct == 4 and tord == [0, 1, 2, 3, 4]
pr("    omega_4 is regular along every exceptional curve (three independent ways), and not identically 0 on E_q")

# --- (4) Appendix B ----------------------------------------------------------------------
# chart beta = 1 (D = 1), A = E - alpha = l_{(-1,0)} = t^2, B = E + alpha = l_{(1,0)} = t^2 s^2
xp = chart_solve(D, ell((-1, 0)), ell((1, 0)), t**2, t**2 * s**2)
num, dn = pullback(xp, t, s, dt, ds)
cs = [sp.cancel(cc / dn) for cc in coeffs_in(num, dt, ds)]
Delta = (s**2 * t**2 - 1) * (s**2 * t**2 + 1) * (s**2 * t**2 + t**2 - 2) * (s**2 * t**2 + t**2 + 2)
printed = [
    -16 * (s**2 - 1) ** 2 / ((t**4 - 1) * Delta),
    -64 * s * t * (s**2 - 1) / ((t**4 - 1) * Delta),
    48 * t**2 * (s**2 * t**4 - 2 * s**2 + 1) / ((t**4 - 1) * Delta),
    32 * s * t**3 * (2 * s**2 + 1) / ((s**2 + 1) * Delta),
    16 * s**2 * t**4 / ((s**2 + 1) * Delta),
]
diffs = [sp.simplify(cs[k] - printed[k]) for k in range(5)]
pr(f"(4) Appendix B coefficients c_0..c_4 at (0:0:1) agree with the recomputation: {[d == 0 for d in diffs]}")
assert all(d == 0 for d in diffs)

print("\n".join(str(r) for r in out))
print("v2_differential: all assertions passed")
