"""Structure of the 4-webs of the off-node quartics on 7a and 8c (and 8a): directional part, factorisation, degree
in the point coordinate on the incidence variety (a dual-pencil first integral needs degree 1), and the exact
log-orders along the exceptional curves.
Usage: python3 -B web_structure.py data/offnode_7a_m4.json
"""
import json
import sys

import sympy as sp

a, b, p, u = sp.symbols("a b p u")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
data = json.load(open(sys.argv[1]))
for i, s_ in enumerate(data["solutions"]):
    N = sp.sympify(s_["N"])
    # incidence form in (a, p, u): x = (1, a, a p - u), tangent line (u : -p : 1)
    FN = sp.factor(sp.expand(N.subs({x0: 1, x1: a, x2: a * p - u, w0: u, w1: -p, w2: 1}, simultaneous=True)))
    # point coordinates: (a, b) with b = a p - u; the directional quartic at the point (a, b) in the slope p
    G = sp.expand(N.subs({x0: 1, x1: a, x2: b, w0: a * p - b, w1: -p, w2: 1}, simultaneous=True))
    cst, facs = sp.factor_list(G)
    point = [f for f, e in facs if not f.has(p)]
    direc = [(f, e) for f, e in facs if f.has(p)]
    print(f"{data['config']} solution {i}:")
    print("  point factors:", [sp.factor(f) for f in point])
    for f, e in direc:
        Pf = sp.Poly(f, p)
        print(f"  directional factor: degree {Pf.degree()} in p, total degree {sp.Poly(f, a, b).total_degree()} in (a, b), multiplicity {e}")
        disc = sp.factor(sp.discriminant(f, p))
        print("  discriminant in p (factored):", disc if len(str(disc)) < 600 else str(disc)[:600] + " ...")
    R = sp.Mul(*[f**e for f, e in direc])
    Ru = sp.expand(R.subs(b, a * p - u))
    print("  degree in a on the incidence (a, p, u):", sp.Poly(Ru, a).degree(),
          "(Carlson's web: 1; a first integral on the dual plane needs 1 after removing point factors)")
    # zero locus of the web as a tensor: all coefficients in p vanish
    cs = sp.Poly(R, p).all_coeffs()
    g = cs[0]
    for c in cs[1:]:
        g = sp.gcd(g, c)
    print("  gcd of the coefficients (curve where the web degenerates):", sp.factor(g))
