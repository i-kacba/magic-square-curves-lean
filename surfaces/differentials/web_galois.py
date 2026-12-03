"""Galois structure of the directional quartic of a web (in the slope p over Q(a, b)): resolvent cubic and its
factorisation; if it splits, the roots over the biquadratic extension.
Usage: python3 -B web_galois.py data/offnode_7a_m4.json
"""
import json
import sys

import sympy as sp

a, b, p, z = sp.symbols("a b p z")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
data = json.load(open(sys.argv[1]))
N = sp.sympify(data["solutions"][0]["N"])
G = sp.expand(N.subs({x0: 1, x1: a, x2: b, w0: a * p - b, w1: -p, w2: 1}, simultaneous=True))
facs = sp.factor_list(G)[1]
R = [f for f, e in facs if f.has(p)][0]
c4, c3, c2, c1, c0 = sp.Poly(R, p).all_coeffs()
# depressed / general resolvent cubic of c4 p^4 + c3 p^3 + c2 p^2 + c1 p + c0 (roots r_i):
# z = r1 r2 + r3 r4 etc.:  z^3 - (c2/c4) z^2 + (c1 c3/c4^2 - 4 c0/c4) z - (c1^2/c4^2 + c0 c3^2/c4^3 - 4 c0 c2/c4^2)
res = sp.expand(c4**3 * (z**3 - (c2 / c4) * z**2 + (c1 * c3 / c4**2 - 4 * c0 / c4) * z
                         - (c1**2 / c4**2 + c0 * c3**2 / c4**3 - 4 * c0 * c2 / c4**2)))
res = sp.factor(sp.cancel(res))
print("resolvent cubic (scaled):", res if len(str(res)) < 1500 else str(res)[:1500])
fl = sp.factor_list(sp.numer(sp.together(res)), z)
print("factor degrees in z:", [sp.Poly(f, z).degree() for f, e in fl[1] if f.has(z)])

# quadratic subfields: theta_k = (r1 + r2 - r3 - r4)^2 = s1^2 - 4 (c2/c4 - z_k), s1 = -c3/c4
zs = [sp.solve(f, z)[0] for f, e in fl[1] if f.has(z)]
s1 = -c3 / c4
for k, zk in enumerate(zs):
    th = sp.factor(sp.cancel(s1**2 - 4 * (c2 / c4 - zk)))
    print(f"theta_{k} =", th)
