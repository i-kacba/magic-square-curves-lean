"""Check, formula by formula, the hand computations printed in Carlson's Computation 4.1, Remark 4.3 and
Remark 5.6 (the "by hand" route of the paper), against formula (2).  Exact.  Run: python3 -B v2b_printed_formulas.py
"""
import sympy as sp

from common import CELLS, CENTRE, Nt, cross, den

out = []
pr = out.append
f, s, df, ds = sp.symbols("f s df ds")
u, v, du, dv = sp.symbols("u v du dv")
E, g, dE, dg = sp.symbols("E gamma dE dgamma")


def numer(x, d):
    return sp.expand(Nt(x, cross(x, d)))


def coeff(P, gens, mon):
    return sp.expand(sp.Poly(P, *gens).coeff_monomial(mon))


# Computation 4.1(1), corner line L_(1,0): chart D = 1, x = (f - s, s, 1), f = m + S, s = S
x = (f - s, s, 1)
d = (df - ds, ds, 0)
N = numer(x, d)
c_ds4 = coeff(N, (df, ds), ds**4)
c_dfds3 = coeff(N, (df, ds), df * ds**3)
ok1 = sp.expand(c_ds4 - (-2 * f * (s - f) * (f**2 - 1))) == 0 and sp.expand(c_dfds3 - 6 * f * (s - f) * (f**2 - 1)) == 0
pr(f"4.1(1) corner line: ds^4, df ds^3 coefficients = -2f(s-f)(f^2-1), 6f(s-f)(f^2-1): {ok1}")
# edge line L_(1,1): x = (f - s - 1, s, 1), f = m + S + D
x = (f - s - 1, s, 1)
d = (df - ds, ds, 0)
N = numer(x, d)
c_ds4 = coeff(N, (df, ds), ds**4)
c_dfds3 = coeff(N, (df, ds), df * ds**3)
ok2 = (sp.expand(c_ds4 - (-2 * f * (f - 1) * (f - 2) * (s + 1 - f))) == 0
       and sp.expand(c_dfds3 - 6 * f * (f - 1) * (f - 2) * (s + 1 - f)) == 0)
pr(f"4.1(1) edge line: ds^4, df ds^3 coefficients = -2f(f-1)(f-2)(s+1-f), 6f(f-1)(f-2)(s+1-f): {ok2}")
# centre line: chart S = 1, x = (E, 1, gamma)
x = (E, 1, g)
d = (dE, 0, dg)
N = numer(x, d)
printed = [E**2 * (1 - E**2), 0, 3 * E**2 * (E**2 + g**2 - 1), 2 * g * E * (1 - g**2 - 3 * E**2), 3 * E**2 * g**2]
got = [coeff(N, (dE, dg), dE**k * dg ** (4 - k)) for k in range(5)]
ok3 = all(sp.expand(a_ - b_) == 0 for a_, b_ in zip(got, printed))
pr(f"4.1(1) centre line: coefficients of dg^4, dE dg^3, dE^2 dg^2, dE^3 dg, dE^4 as printed: {ok3}")

# Computation 4.1(2): lowest-degree parts at the three representative triple points
def low_part(x, d, deg):
    N = numer(x, d)
    P = sp.Poly(N, u, v, du, dv)
    return sp.expand(sum(cf * u**mo[0] * v**mo[1] * du**mo[2] * dv**mo[3] for mo, cf in P.terms() if mo[0] + mo[1] == deg)), \
        min(mo[0] + mo[1] for mo in P.monoms())


lp, o = low_part((1, 1 + u, v), (0, du, dv), 1)
ok4 = o == 1 and sp.expand(lp - (2 * u * dv**4 - 6 * u * du**2 * dv**2 + 4 * v * du**3 * dv)) == 0
pr(f"4.1(2) at (1:1:0): o = {o}, degree-1 part = 2u dv^4 - 6u du^2 dv^2 + 4v du^3 dv: {ok4}")
lp, o = low_part((u, v, 1), (du, dv, 0), 2)
ok5 = o == 2 and sp.expand(lp - (u**2 * dv**4 - 3 * u**2 * du**2 * dv**2 + 2 * u * v * du**3 * dv)) == 0
pr(f"4.1(2) at (0:0:1): o = {o}, degree-2 part = u^2 dv^4 - 3u^2 du^2 dv^2 + 2uv du^3 dv: {ok5}")
lp, o = low_part((u, 1, 1 + v), (du, 0, dv), 2)
ok6 = o == 2 and sp.expand(lp - (u**2 * dv**4 - 4 * u * v * du**3 * dv + 3 * u**2 * du**4)) == 0
pr(f"4.1(2) at (0:1:1): o = {o}, degree-2 part = u^2 dv^4 - 4uv du^3 dv + 3u^2 du^4: {ok6}")

# Remark 4.3: restriction to a ramification curve over the centre line
x = (E, 1, g)
prodc = sp.factor(sp.prod([(E + i + j * g) for (i, j) in CELLS if (i, j) != CENTRE]).subs(E, 0))
c0 = sp.cancel(printed[0] / (E**2 * sp.prod([(E + i + j * g) for (i, j) in CELLS if (i, j) != CENTRE])))
ok7 = sp.simplify(c0.subs(E, 0) - 1 / (g**2 * (g**2 - 1) ** 2)) == 0 and sp.expand(prodc - g**2 * (1 - g**2) ** 2) == 0
pr(f"Remark 4.3: prod_(c != centre) l_c = gamma^2 (1-gamma^2)^2 at m = 0 and omega_4|R = dgamma^4/(gamma^2 (gamma^2-1)^2): {ok7}")

# Remark 5.6 (not used in the proof): discriminant of Q(a, b; 1, p) in p, and the zeros of eta_4 as a tensor
a, b, p = sp.symbols("a b p")
Qp = sp.expand(Nt((1, a, b), cross((1, a, b), (0, 1, p))))
disc = sp.factor(sp.discriminant(Qp, p))
Dprod = (1 - a**2) * (1 - b**2) * (1 - (a - b) ** 2) * (1 - (a + b) ** 2)
T = (a**2 - b**2) ** 2 + 2 * (a**2 + b**2) - 3
ok8 = sp.expand(disc - (-432 * a**2 * b**2 * Dprod * T)) == 0
pr(f"Remark 5.6: disc_p Q(a,b;1,p) = -432 a^2 b^2 D T, T = (a^2-b^2)^2 + 2(a^2+b^2) - 3: {ok8}; factor over Q: {sp.factor_list(T)[1]}")
coeffs = sp.Poly(Qp, p).all_coeffs()
zeros = sp.solve(coeffs, [a, b], dict=True)
pr(f"Remark 5.6: eta_4 vanishes as a tensor in the chart m = 1 exactly at {sorted((z[a], z[b]) for z in zeros)}")
ok9 = sorted((z[a], z[b]) for z in zeros) == sorted([(1, 0), (-1, 0), (0, 1), (0, -1)])
assert all([ok1, ok2, ok3, ok4, ok5, ok6, ok7, ok8, ok9])
print("\n".join(out))
print("v2b_printed_formulas: all assertions passed")
