"""The 7a web splits over the biquadratic extension Q(a, b)(sqrt t1, sqrt t2) into four foliations db = p_i da.
Compute the four slopes p_i exactly, check them, and look for Darboux integrating factors
mu = prod f_j^lambda_j (f_j from a list of candidate invariant curves) with d(mu (db - p_i da)) = 0.
Chart m = 1, a = S/m, b = D/m.
Usage: python3 -B web_foliations.py data/offnode_7a_m4.json
"""
import json
import sys
from itertools import product

import sympy as sp

a, b, p = sp.symbols("a b p")
s1, s2 = sp.symbols("s1 s2")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
data = json.load(open(sys.argv[1]))
N = sp.sympify(data["solutions"][0]["N"])
G = sp.expand(N.subs({x0: 1, x1: a, x2: b, w0: a * p - b, w1: -p, w2: 1}, simultaneous=True))
R = [f for f, e in sp.factor_list(G)[1] if f.has(p)][0]
c4, c3, c2, c1, c0 = sp.Poly(R, p).all_coeffs()
e1, e2, e3 = -c3 / c4, c2 / c4, -c1 / c4
# square classes found by web_galois.py
T1 = 2 * (b + 1) * (a - b + 1) * (a + b - 1)       # theta_1 = T1 * square
T2 = -2 * (b - 1) * (a - b - 1) * (a + b + 1)      # theta_2 = T2 * square
# (r1 + r2 - r3 - r4) etc. are e1^2 - 4 e2 + 4 z_k under square roots; build the roots symbolically:
# r = (e1 + eps0 sqrt(th0) + eps1 sqrt(th1) + eps2 sqrt(th2)) / 4 with sqrt(th0) sqrt(th1) sqrt(th2) = e1^3 - 4 e1 e2 + 8 e3
z = sp.symbols("z")
c4_, c3_, c2_, c1_, c0_ = c4, c3, c2, c1, c0
res = sp.numer(sp.together(c4**3 * (z**3 - (c2 / c4) * z**2 + (c1 * c3 / c4**2 - 4 * c0 / c4) * z
                                     - (c1**2 / c4**2 + c0 * c3**2 / c4**3 - 4 * c0 * c2 / c4**2))))
zs = [sp.solve(f, z)[0] for f, e in sp.factor_list(res, z)[1] if f.has(z)]
th = [sp.cancel(e1**2 - 4 * (e2 - zk)) for zk in zs]
# identify which theta is a square times T1, T2, T1*T2
def sqrt_ratio(t, T):
    q = sp.factor(sp.cancel(t / T))
    r = sp.sqrt(q)
    r = sp.factor(sp.powsimp(sp.sqrtdenest(r), force=True))
    return r
idx = {}
for k, t in enumerate(th):
    for name, T in (("T1", T1), ("T2", T2), ("T1T2", T1 * T2)):
        q = sp.factor(sp.cancel(t / T))
        n_, d_ = sp.fraction(q)
        if all(e % 2 == 0 for _, e in sp.factor_list(n_)[1]) and all(e % 2 == 0 for _, e in sp.factor_list(d_)[1]) \
                and sp.factor_list(n_)[0] > 0 and sp.factor_list(d_)[0] > 0:
            idx[name] = (k, sp.sqrt(sp.factor_list(n_)[0] / sp.factor_list(d_)[0]) *
                         sp.Mul(*[f ** (e // 2) for f, e in sp.factor_list(n_)[1]]) /
                         sp.Mul(*[f ** (e // 2) for f, e in sp.factor_list(d_)[1]]))
print("matched:", {k: v[0] for k, v in idx.items()})
q1 = idx["T1"][1]   # sqrt(theta_1) = q1 * s1, s1^2 = T1
q2 = idx["T2"][1]
q0 = idx["T1T2"][1]  # sqrt(theta_0) = q0 * s1 * s2  (up to the sign fixed below)
prod_target = sp.cancel(e1**3 - 4 * e1 * e2 + 8 * e3)
sign = sp.simplify(prod_target / (q0 * q1 * q2 * T1 * T2))
print("sign/scale of the product relation:", sign)
roots = []
for eps1, eps2 in product((1, -1), repeat=2):
    r = (e1 + sign * q0 * (eps1 * s1) * (eps2 * s2) + q1 * eps1 * s1 + q2 * eps2 * s2) / 4
    roots.append(sp.cancel(r))


def reduce_s(expr):
    expr = sp.expand(expr)
    return sp.expand(expr.subs({s1**2: T1, s2**2: T2}))


# verify each root: R(p_i) = 0 in Q(a,b)[s1, s2]/(s1^2 - T1, s2^2 - T2)
for i, r in enumerate(roots):
    val = sp.together(R.subs(p, r))
    num = sp.expand(sp.numer(val))
    num = sp.Poly(num, s1, s2)
    red = 0
    for (i1, i2), cf in num.terms():
        red += cf * T1 ** (i1 // 2) * T2 ** (i2 // 2) * s1 ** (i1 % 2) * s2 ** (i2 % 2)
    print(f"root {i} satisfies the quartic: {sp.expand(red) == 0}")

out = {"T1": str(T1), "T2": str(T2), "roots": [str(r) for r in roots]}
json.dump(out, open("data/foliations_7a.json", "w"), indent=1)
print("roots written to data/foliations_7a.json")
