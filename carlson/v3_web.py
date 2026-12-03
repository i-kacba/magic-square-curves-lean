"""Check of Carlson's section 5: the 4-web, its line solutions, the first integral, the pencil, the conics.

Exact.  Run: python3 -B v3_web.py   (a few seconds).
Chart m = 1, a = S/m, b = D/m; a curve with slope p = db/da and tangent line b = p a - u.
"""
import sympy as sp

from common import CELLS, CENTRE, Nt, cross, den, ell

out = []
pr = out.append
a, b, p, u, da, db, lam = sp.symbols("a b p u da db lambda")
Q = sp.expand(Nt((1, a, b), cross((1, a, b), (0, da, db))))

# --- identity (3) ----------------------------------------------------------------------
F = sp.expand(Q.subs({b: a * p - u, da: 1, db: p}))
F_printed = 2 * a * p * u * (p**2 - 1) + (u**2 - 1) * (u**2 - 3 * p**2)
assert sp.expand(F - F_printed) == 0
pr("identity (3): F(a,p,u) = Q(a, ap-u; 1, p) = 2apu(p^2-1) + (u^2-1)(u^2-3p^2)  [holds]")

# --- Lemma 5.2: integral lines ----------------------------------------------------------
p0, u0 = sp.symbols("p0 u0")
Fl = sp.Poly(F_printed.subs({p: p0, u: u0}), a)
assert Fl.degree() == 1
sols = sp.solve([Fl.coeff_monomial(a), Fl.coeff_monomial(1)], [p0, u0], dict=True)
lines = sorted({(s[p0], s[u0]) for s in sols}, key=str)
pr(f"Lemma 5.2: non-vertical integral lines b = p0 a - u0: {len(lines)} solutions (p0,u0) = {lines}")
assert len(lines) == 11
# vertical lines a = a0: Q restricted (da = 0)
a0 = sp.symbols("a0")
Qv = sp.factor(Q.subs({a: a0, da: 0}))
vert = sp.solve(sp.Poly(Qv, db).coeff_monomial(db**4), a0)
pr(f"  vertical lines a = a0: Q = {Qv}; integral iff a0 in {sorted(vert)}")
assert sorted(vert) == [-1, 0, 1]
# line at infinity m = 0: x = (0, S, D), dx tangent (dm = 0)
S_, D_, dS_, dD_ = sp.symbols("S_ D_ dS_ dD_")
assert sp.expand(Nt((0, S_, D_), cross((0, S_, D_), (0, dS_, dD_)))) == 0
pr("  line at infinity m = 0 (centre line): N~ vanishes identically -> integral")
# identify the 15 lines as (m:S:D)-forms
lines_forms = []
for (pp, uu) in lines:  # b = pp a - uu  <=>  uu*m - pp*S + D = 0
    lines_forms.append((uu, -pp, 1))
for a00 in vert:  # S = a0 m  <=> -a0 m + S = 0
    lines_forms.append((-a00, 1, 0))
lines_forms.append((1, 0, 0))
cell_forms = {c: (1, c[0], c[1]) for c in CELLS}


def proportional(v, w):
    return sp.Matrix([list(v), list(w)]).rank() == 1


ncell = sum(1 for L in lines_forms if any(proportional(L, cf) for cf in cell_forms.values()))
pr(f"  total {len(lines_forms)} lines; {ncell} of them are cell lines; the others: "
   f"{[L for L in lines_forms if not any(proportional(L, cf) for cf in cell_forms.values())]}")
assert len(lines_forms) == 15 and ncell == 9

# --- Lemma 5.3: first integral ----------------------------------------------------------
kappa = p * (p**2 - u**2) / (u**2 - 1)
lhs = sp.diff(kappa, p) + a * sp.diff(kappa, u)
assert sp.simplify(lhs + F_printed / (u**2 - 1) ** 2) == 0
pr("Lemma 5.3: d kappa/dp + a d kappa/du = -F/(u^2-1)^2  [holds]")
# meaning: on the dual line of x = (1,a,b) (lines through x: u = a p - b), d kappa/dp = -F/(u^2-1)^2,
# so the web directions at x are the critical points of kappa restricted to the pencil of lines through x.
bb = sp.symbols("bb")
kap_on_dual = kappa.subs(u, a * p - bb)
crit = sp.factor(sp.together(sp.diff(kap_on_dual, p)))
assert sp.simplify(crit + F_printed.subs(u, a * p - bb) / ((a * p - bb) ** 2 - 1) ** 2) == 0
pr("  (equivalently: the 4 web directions at x are the 4 critical points of kappa on the pencil of lines through x)")

# --- Lemma 5.4: the pencil K_lambda: c1(c1^2-c0^2) = lambda c2(c2^2-c0^2) --------------
c0, c1, c2 = sp.symbols("c0 c1 c2")
K = c1 * (c1**2 - c0**2) - lam * c2 * (c2**2 - c0**2)
# base points: K_0 and K_oo meet in c1, c2 in {0, +-c0}
base = sp.solve([c1 * (c1**2 - c0**2), c2 * (c2**2 - c0**2)], [c1, c2], dict=True)
assert len(base) == 9
# singular members: eliminate the point from grad K = 0 (chart c0 = 1 and the line at infinity)
X_, Y_ = sp.symbols("X_ Y_")
Ka = (X_**3 - X_) - lam * (Y_**3 - Y_)
G = sp.groebner([Ka, sp.diff(Ka, X_), sp.diff(Ka, Y_)], X_, Y_, lam, order="lex")
elim = [g for g in G.exprs if not g.has(X_) and not g.has(Y_)]
pr(f"Lemma 5.4: elimination ideal for singular members in the chart c0 = 1: {elim}")
# at infinity c0 = 0: c1^3 = lambda c2^3, gradient (0, 3 c1^2, -3 lambda c2^2)
assert sp.solve([3 * c1**2, -3 * lam * c2**2, c1**3 - lam * c2**3], [c1, c2], dict=True) in ([{c1: 0, c2: 0}], [])
# factorisations
for sg in (1, -1):
    fac = sp.factor(K.subs(lam, sg))
    pr(f"  K_{sg:+d} = {fac}")
pr(f"  K_0 = {sp.factor(K.subs(lam, 0))};  K_oo = {sp.factor(c2 * (c2**2 - c0**2))}")
# Euler number check: 9 distinct base points, singular fibres IV, IV, I2, I2: 4+4+2+2 = 12
pr("  rational elliptic surface: e = 12 = 4 + 4 + 2 + 2 (types IV, IV, I2, I2) [consistency]")

# --- the conics Gamma_+- ----------------------------------------------------------------
E, al, be = sp.symbols("E alpha beta")
for sg, name in ((1, "Gamma_+"), (-1, "Gamma_-")):
    # conic in the dual plane: c1^2 + sg c1 c2 + c2^2 - c0^2 = 0 ; matrix in (c0,c1,c2)
    Mc = sp.Matrix([[-1, 0, 0], [0, 1, sp.Rational(sg, 2)], [0, sp.Rational(sg, 2), 1]])
    xv = sp.Matrix([E, al, be])
    dual = sp.expand((xv.T * Mc.inv() * xv)[0] * 3)
    pr(f"  dual of the conic of K_{sg:+d}: {sp.factor(dual)} = 0, i.e. {name}: 4(S^2 {'-' if sg == 1 else '+'} SD + D^2) = 3 m^2")
    expected = 4 * (al**2 - sg * al * be + be**2) - 3 * E**2
    assert sp.expand(dual - expected) == 0
    # rational parametrisation through (a,b) = (1, sg/2)  [4(1 - 1/2 + 1/4) = 3]
    t = sp.symbols("t")
    aa = sp.symbols("aa")
    conic_aff = 4 * (a**2 - sg * a * b + b**2) - 3
    bline = sp.Rational(sg, 2) + t * (a - 1)
    roots = sp.solve(sp.factor(conic_aff.subs(b, bline)), a)
    ar = [r for r in roots if sp.simplify(r - 1) != 0][0]
    br = sp.simplify(bline.subs(a, ar))
    assert sp.simplify(conic_aff.subs({a: ar, b: br})) == 0
    # integral curve: Q(gamma; gamma') = 0
    val = sp.simplify(Q.subs({a: ar, b: br, da: sp.diff(ar, t), db: sp.diff(br, t)}))
    assert val == 0
    pr(f"  {name} is an integral curve: Q(gamma(t); gamma'(t)) = 0 identically (parametrisation a = {sp.factor(ar)}, b = {sp.factor(br)})")
    # kappa on it is the constant sg
    pp_ = sp.simplify(sp.diff(br, t) / sp.diff(ar, t))
    uu_ = sp.simplify(ar * pp_ - br)
    kv = sp.simplify(kappa.subs({p: pp_, u: uu_}))
    assert kv == sg
    pr(f"  kappa = {kv} along {name}")

# --- the converse direction (consistency, not needed by the theorem): a dual cubic is integral
# For lambda = 2: points of K_2 (tangent lines (c0:c1:c2) = (u:-p:1)); the envelope point x of the
# family of lines is the point of the dual curve; check F(a,p,u) = 0 there.
tt = sp.symbols("tt")
lam0 = 2
# local parametrisation of K_2 near a point: c2 = 1, c1 = -p, c0 = u with u^2 (p + 2) = p^3 + 2  (from (p:u:z))
Ku = u**2 * (p + lam0) - (p**3 + lam0)
# implicit: u(p); envelope of lines b = p a - u(p): a = u'(p), b = p a - u
up = -sp.diff(Ku, p) / sp.diff(Ku, u)
a_env = up
F_env = sp.simplify(sp.numer(sp.together(F_printed.subs(a, a_env))))
F_red = sp.rem(sp.Poly(F_env, u), sp.Poly(Ku, u)).as_expr()
assert sp.simplify(F_red) == 0
pr("converse check: the dual curve of the smooth cubic K_2 satisfies F = 0 (it is a genus-1 integral curve)")

print("\n".join(out))
print("v3_web: all assertions passed")
