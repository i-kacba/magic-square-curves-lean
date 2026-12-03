"""Sections of the normal-form fibration of 7b (PART2.md, section 3.4), by hand:
R1 (image of the degenerate section q = 1), Z0 (T = 1/2), the relation
R1 + Z0 = (2(p^2-1)^2, 0) (2-torsion), and the sections R1 + 2S for S = R1, 2R1:
q^2 = T(3R1), T(5R1) with the odd part of 2T - 1.  Exact (sympy).
Run: python y7b_sections.py
"""
import sympy as sp
p = sp.symbols('p')
a, b, c, d = p**2, 1 - p**2, 2*(p**2 - 1), 3 - 2*p**2
A2, A4 = sp.expand(b*c + a*d), sp.expand(b*c*a*d)
def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if sp.simplify(x1 - x2) == 0:
        if sp.simplify(y1 + y2) == 0: return None
        lam = (3*x1**2 + 2*A2*x1 + A4) / (2*y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = sp.cancel(lam**2 - A2 - x1 - x2)
    y3 = sp.cancel(-(y1 + lam*(x3 - x1)))
    return (x3, y3)
R1 = (sp.expand(a*c), sp.expand(a*c))
R2 = add(R1, R1)
R3 = add(R2, R1)
def report(R, name):
    T = sp.factor(sp.cancel(R[0] / (a*c)))
    g = sp.factor(sp.cancel(2*T - 1))
    print(name, ' T =', T)
    print('    2T - 1 =', g)
for R, nm in [(R1, 'R1'), (R3, '3R1'), (add(R1, (0, 0)), 'R1+T0')]:
    report(R, nm)
Z0 = (sp.expand(p**2*(p**2-1)), sp.expand(p**2*(p**2-1)*(2-p**2)))
assert sp.expand(Z0[1]**2 - (Z0[0]**3 + A2*Z0[0]**2 + A4*Z0[0])) == 0
neg = lambda P: (P[0], -P[1])
roots = [0, sp.expand(-b*c), sp.expand(-a*d)]
for nm, P in [('R1+Z0', add(R1, Z0)), ('R1-Z0', add(R1, neg(Z0)))]:
    x = sp.factor(P[0])
    print(nm, 'x =', x)
    print('   x - e_i:', [sp.factor(sp.cancel(P[0] - e)) for e in roots])

twoR1 = add(R1, R1)
R = R1
for k in (3, 5):
    R = add(R, twoR1)
    T = sp.factor(sp.cancel(R[0] / (a*c)))
    num, den = sp.fraction(sp.factor(sp.cancel(2*T - 1)))
    odd = [f for f, e in sp.factor_list(num)[1] + sp.factor_list(den)[1] if e % 2]
    print(f"{k}R1: q^2 = T = {T}")
    print(f"     odd factors of 2q^2 - 1: {odd};  b = 2 + {sum(sp.Poly(f, p).degree() for f in odd)}")
