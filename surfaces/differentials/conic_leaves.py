"""All smooth conics that are integral curves of the web of an off-node quartic (7a or 8c).

A conic f = 0 is an integral curve iff f divides G(a, b; -f_a, f_b), G the directional quartic of the web
(point factors removed).  Charts: f = b^2 + c1 a b + c2 a^2 + c3 b + c4 a + c5 (b^2 coefficient 1), and the
remaining case f = a b + c2 a^2 + c3 b + c4 a + c5 (no b^2, coefficient of a b normalised; f must still contain b),
and f = a^2 + ... without b (then the conic is a pair of vertical lines: not smooth, skipped).  The remainder of G
modulo f (as polynomials in b over Q(c)[a]) gives polynomial equations in c; they are written for Singular, which
computes a Groebner basis and the solutions (`conic_leaves.sing`).
Usage: python3 -B conic_leaves.py data/offnode_7a_m4.json out.sing
"""
import json
import sys

import sympy as sp

a, b, p, q = sp.symbols("a b p q")
c1, c2, c3, c4, c5 = sp.symbols("c1 c2 c3 c4 c5")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
data = json.load(open(sys.argv[1]))
N = sp.sympify(data["solutions"][0]["N"])
G = sp.expand(N.subs({x0: 1, x1: a, x2: b, w0: a * p - b * q, w1: -p, w2: q}, simultaneous=True))
R = sp.Mul(*[f**e for f, e in sp.factor_list(G)[1] if f.has(p) or f.has(q)])
out = []
for chart, f in (("b2", b**2 + c1 * a * b + c2 * a**2 + c3 * b + c4 * a + c5),
                 ("ab", a * b + c2 * a**2 + c3 * b + c4 * a + c5)):
    T = sp.expand(R.subs({p: -sp.diff(f, a), q: sp.diff(f, b)}, simultaneous=True))
    if chart == "b2":
        rem = sp.rem(sp.Poly(T, b), sp.Poly(f, b))  # f monic in b
        coeffs_b = sp.Poly(rem.as_expr(), b).all_coeffs()
        eqs = []
        for cb in coeffs_b:
            eqs += sp.Poly(sp.expand(cb), a).coeffs()
        vars_ = "c1,c2,c3,c4,c5"
    else:
        # f = b (a + c3) + (c2 a^2 + c4 a + c5): on f = 0, b = -(c2 a^2 + c4 a + c5)/(a + c3)
        bsol = -(c2 * a**2 + c4 * a + c5) / (a + c3)
        val = sp.together(T.subs(b, bsol))
        num = sp.expand(sp.numer(val))
        eqs = sp.Poly(num, a).coeffs()
        vars_ = "c2,c3,c4,c5"
    eqs = [e for e in eqs if e != 0]
    out.append((chart, vars_, eqs))
    print(f"chart {chart}: {len(eqs)} equations, max degree {max(sp.Poly(e).total_degree() for e in eqs)}")

with open(sys.argv[2], "w") as fh:
    for chart, vars_, eqs in out:
        fh.write(f'ring r_{chart} = 0,({vars_}),dp;\n')
        fh.write(f'ideal I_{chart} =\n' + ",\n".join(str(e).replace("**", "^") for e in eqs) + ";\n")
        fh.write(f'ideal G_{chart} = std(I_{chart});\n')
        fh.write(f'"chart {chart}: dimension"; dim(G_{chart}); "vdim"; vdim(G_{chart});\n')
        fh.write(f'LIB "primdec.lib"; list L_{chart} = minAssGTZ(G_{chart}); "components:"; L_{chart};\n')
    fh.write("quit;\n")
print("written", sys.argv[2])
