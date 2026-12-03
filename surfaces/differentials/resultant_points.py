"""Fast exact test that the degree-12 factor R12 of the resultant of the two 8a webs is not an integral curve.

f = R12 is Q-irreducible, and the webs are defined over Q, so either every geometric component of {f = 0} is an
integral curve of web i or none is (Galois permutes the components transitively and preserves integrality).
It is not iff T_i = G_i(a, b; -f_a, f_b) does not vanish identically on {f = 0}.  We restrict to the vertical
line a = a0 (a rational number), factor f(a0, b) over Q, and reduce T_i(a0, b) modulo each irreducible factor h:
a non-zero remainder exhibits points of {f = 0} (the roots of h, in a number field) where T_i is not zero.
Exact.  Run: python3 -B resultant_points.py
"""
import json

import sympy as sp

a, b, p, q = sp.symbols("a b p q")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
data = json.load(open("data/offnode_8a_m4.json"))
G = []
for s_ in data["solutions"]:
    N = sp.sympify(s_["N"])
    G.append(sp.expand(N.subs({x0: 1, x1: a, x2: b, w0: a * p - b * q, w1: -p, w2: q}, simultaneous=True)))
gcd = sp.gcd(G[0], G[1])
g0 = sp.Poly(sp.cancel(G[0] / gcd).subs(q, 1), p)
g1 = sp.Poly(sp.cancel(G[1] / gcd).subs(q, 1), p)
R = sp.factor_list(sp.resultant(g0.as_expr(), g1.as_expr(), p))
f = [g for g, e in R[1] if sp.Poly(g, a, b).total_degree() > 1]
assert len(f) == 1
f = f[0]
print("degree of the non-linear factor:", sp.Poly(f, a, b).total_degree())
fa, fb = sp.diff(f, a), sp.diff(f, b)
for a0 in (2, 3):
    fb0 = sp.Poly(f.subs(a, a0), b)
    facs = sp.factor_list(fb0.as_expr())[1]
    for i, Gi in enumerate(G):
        Ti = sp.Poly(sp.expand(Gi.subs({a: a0, p: -fa.subs(a, a0), q: fb.subs(a, a0)}, simultaneous=True)), b)
        res = []
        for h, e in facs:
            hp = sp.Poly(h, b)
            res.append((hp.degree(), Ti.rem(hp).is_zero))
        print(f"a = {a0}: f(a, b) factors in degrees {[d for d, _ in res]}; web {i}: T_i vanishes at the roots: {[z for _, z in res]}")
