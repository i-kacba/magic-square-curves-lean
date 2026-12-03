"""The resultant of the two quartic webs on 8a.

The two forms eta_i = N_i(x; x cross dx)/prod l_c^2 (data/offnode_8a_m4.json) span the symmetric 4-differentials of
X_8a off the nodes.  At a point x = (1 : a : b) the web directions of eta_i are the roots of the binary quartic
G_i(p : q) = N_i((1, a, b); (a p - b q, -p, q)) in the slope (p : q) of the tangent line.  A curve on which both
forms vanish has, at a general point, a tangent direction that is a common root, so its plane image lies in
{Res_(p:q)(G_1, G_2) = 0} unless the two quartics share a factor identically.
Prints the factorisation of the resultant over Q.  Exact.  Run: python3 -B resultant.py
"""
import json

import sympy as sp

a, b, p, q = sp.symbols("a b p q")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
data = json.load(open("data/offnode_8a_m4.json"))
G = []
for s_ in data["solutions"]:
    N = sp.sympify(s_["N"])
    Gi = sp.expand(N.subs({x0: 1, x1: a, x2: b, w0: a * p - b * q, w1: -p, w2: q}, simultaneous=True))
    G.append(Gi)
gcd = sp.gcd(G[0], G[1])
print("gcd of the two binary quartics (as polynomials in a, b, p, q):", sp.factor(gcd))
g0 = sp.Poly(sp.cancel(G[0] / gcd).subs(q, 1), p)
g1 = sp.Poly(sp.cancel(G[1] / gcd).subs(q, 1), p)
print("degrees in p after removing the common factor:", g0.degree(), g1.degree())
R = sp.resultant(g0.as_expr(), g1.as_expr(), p)
R = sp.expand(R)
fl = sp.factor_list(R)
print("resultant: constant", fl[0])
for f, e in fl[1]:
    print(f"  ({f})^{e}   [degree {sp.Poly(f, a, b).total_degree()}]")

# Is a factor f(a, b) of the resultant a common integral curve?  Its tangent direction is (p : q) = (-f_a : f_b);
# f is an integral curve of web i iff f divides G_i(a, b, -f_a, f_b).  The webs are defined over Q, so for a
# Q-irreducible f either every geometric component is integral or none is.
for f, e in fl[1]:
    if sp.Poly(f, a, b).total_degree() == 1:
        continue
    fa, fb = sp.diff(f, a), sp.diff(f, b)
    for i, Gi in enumerate(G):
        Ti = sp.expand(Gi.subs({p: -fa, q: fb}, simultaneous=True))
        r = sp.reduced(Ti, [f], a, b)[1]
        print(f"factor of degree {sp.Poly(f, a, b).total_degree()}: integral curve of web {i}: {r == 0}")
# absolute irreducibility hint: factor over a few quadratic fields
for ext in (sp.I, sp.sqrt(2), sp.sqrt(3), sp.sqrt(-3)):
    for f, e in fl[1]:
        if sp.Poly(f, a, b).total_degree() > 1:
            fl2 = sp.factor_list(f, a, b, extension=ext)[1]
            print(f"over Q({ext}): {len(fl2)} factor(s) of degrees {[sp.Poly(g, a, b).total_degree() for g, _ in fl2]}")
