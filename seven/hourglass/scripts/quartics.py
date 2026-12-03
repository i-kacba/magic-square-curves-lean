"""The plane images of the genus-one graph curves of 7f (hourglass track; exact).

graphs_fast.py finds (numerically) that the six bidegree-(1,1) graph curves with lifts of genus one map onto three
plane quartics Q_A, Q_B, Q_C, each the image of two graphs.  Here: each quartic is a product of two conics that are
conjugate over Q(sqrt 3), and on each conic the seven hourglass cells have the square classes printed below.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/quartics.py
"""
from sympy import symbols, expand, sqrt, factor_list, Rational, simplify

m, S, D, t = symbols('m S D t')
QA = 4*m**4 - m**2*(3*S**2 + 2*S*D + 3*D**2) + 4*S**2*D**2
QB = 4*m**4 - m**2*(4*S**2 + 4*S*D + 3*D**2) + 4*S**2*(S + D)**2
QC = 4*m**4 - m**2*(3*S**2 + 4*S*D + 4*D**2) + 4*D**2*(S + D)**2
assert expand(QA - ((2*m**2 - 2*S*D)**2 - 3*m**2*(S - D)**2)) == 0
assert expand(QB - ((2*m**2 + 2*S*(S + D))**2 - 3*m**2*(2*S + D)**2)) == 0
assert expand(QC - ((2*m**2 + 2*D*(S + D))**2 - 3*m**2*(S + 2*D)**2)) == 0
print("Q_A = (2m^2 - 2SD)^2 - 3 m^2 (S - D)^2")
print("Q_B = (2m^2 + 2S(S+D))^2 - 3 m^2 (2S + D)^2")
print("Q_C = (2m^2 + 2D(S+D))^2 - 3 m^2 (S + 2D)^2")
for name, Q in (("Q_A", QA), ("Q_B", QB), ("Q_C", QC)):
    print(name, "over Q:", factor_list(Q)[1].__len__(), "factor(s); over Q(sqrt 3):",
          [f for f, e in factor_list(Q, extension=sqrt(3))[1]])

# Square classes on the conic C+: 2m^2 - 2SD = sqrt3 m (S - D).  Parametrise through its point (m:S:D) = (0:1:0)
# (check: 0 - 0 = 0).  Lines through (0:1:0): m = t D.  Then 2 t^2 D^2 - 2 S D = sqrt3 t D (S - D) ->
# S (2 + sqrt3 t) = 2 t^2 D + sqrt3 t D -> S = D t (2t + sqrt3)/(2 + sqrt3 t).
r3 = sqrt(3)
Dp = (2 + r3*t)
mp = t*Dp
Sp = t*(2*t + r3)
assert simplify(2*mp**2 - 2*Sp*Dp - r3*mp*(Sp - Dp)) == 0
cells = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1) if (i, j) not in [(1, -1), (-1, 1)]]
print("cells on C+_A (parameter t), factored over Q(sqrt 3):")
for (i, j) in cells:
    f = expand(mp + i*Sp + j*Dp)
    print(f"   ({i:+d},{j:+d}):", factor_list(f, extension=r3))
