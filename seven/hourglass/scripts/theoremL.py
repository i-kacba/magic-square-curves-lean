"""The points of P^1 x P^1 over the all-equal board (1:0:0) on 7f (hourglass track, PART2.md §3).

On Km(E1 x E2) the plane map is (m : S : D) = (2V : S(u) : D(u)) with S = z^2 t0 - z t2, D = -z t0 + z^2 t2
(z = zeta6), t0 = u1^2 u2 - 2 u1 u2^2 + 1, t2 = -(u1^2 u2^2 + u1 - 2 u2), V^2 = (u1^3 - 1) u2 (u2^3 - 1).
S = D = 0 iff t0 = t2 = 0 (the matrix [[z^2, -z], [-z, z^2]] is invertible).  The 8 = (2,2).(2,2) solutions are the
four matching crossings (base points: m = 0 there as well) and the three points (-2 lam, -lam/2), lam^3 = 1, with
V^2 = -81 lam / 16 != 0.  Theorem L (seven/marks/PART2.md) says every rational board lies 2-adically within 1/8 and
3-adically within 1/3 of (1:0:0), hence near one of these three points (and away from the base points, where m = 0).
Run:  REPO/.venv/bin/python seven/hourglass/scripts/theoremL.py
"""
from sympy import symbols, expand, Rational, roots, Poly, groebner, simplify

u1, u2, lam = symbols('u1 u2 lam')
t0 = u1**2 * u2 - 2 * u1 * u2**2 + 1
t2 = -(u1**2 * u2**2 + u1 - 2 * u2)
V2 = (u1**3 - 1) * u2 * (u2**3 - 1)
gb = groebner([t0, t2], u1, u2, order='lex')
print("Groebner basis of (t0, t2) in lex order u1 > u2:", list(gb))
for l in roots(Poly(lam**3 - 1, lam), multiple=True):
    p = {u1: -2 * l, u2: -l / 2}
    assert simplify(t0.subs(p)) == 0 and simplify(t2.subs(p)) == 0
    print("lam =", l, ": (u1, u2) =", (simplify(-2 * l), simplify(-l / 2)), " V^2 =", simplify(V2.subs(p)),
          " = -81 lam/16:", simplify(V2.subs(p) + Rational(81, 16) * l) == 0)
    q = {u1: l, u2: l}
    assert simplify(t0.subs(q)) == 0 and simplify(t2.subs(q)) == 0 and simplify(V2.subs(q)) == 0
print("base points (lam, lam), lam^3 = 1, and (oo, 0): the four matching crossings; V = 0 there")
# (oo, 0): x = 1/u1, x^2 t0 and x^2 t2 at x = 0 vanish at u2 = 0
x = symbols('x')
print("at u1 = oo:", expand((x**2 * t0).subs(u1, 1 / x)).subs(x, 0), ",", expand((x**2 * t2).subs(u1, 1 / x)).subs(x, 0))
