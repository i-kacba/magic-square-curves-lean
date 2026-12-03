"""Which seven-square surfaces share the hourglass mechanism (hourglass track; geometric).

1. Combinatorics: for every seven-cell configuration A and every cell c in A, count the disjoint pairs of
   A - {c} collinear with c in the grid (= nodes of the six-line arrangement A - {c} on the line L_c).
2. Configuration 7a (two complete grid rows i = +-1 plus the centre), in the model of
   seven/marks/REPORT.md, Proposition 1 (rows {-1,1}, c = (0,0)):  s^2 = f(u) f(v),
   t^2 = f(u) * (phi(u) + phi(v))/2,  f(u) = u(u^2-1), phi(u) = (u^2+1)^2 / (4 f(u)) = x([2]A) for x(A) = u
   on E: y^2 = x^3 - x.  We factor the numerator of phi(u) + phi(v): its components are graphs of Moebius maps
   preserving {0, 1, -1, oo}, i.e. images of graphs of the CM automorphisms +-i composed with 2-torsion
   translations, so on E x E the branch curve is a union of elliptic curves.
3. Configuration 7b (Bremner-Sallows; rows {0,1}, c = (-1,-1)): the seventh factor is 2 phi(u) - phi(v) - 1.
   We factor its numerator and compute the genus of its zero curve on E x E.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/other_configs.py
"""
from itertools import combinations
from sympy import symbols, expand, factor_list, Poly, together, fraction, factor

G = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
lines = [s for s in combinations(G, 3)
         if (s[1][0] - s[0][0]) * (s[2][1] - s[0][1]) - (s[1][1] - s[0][1]) * (s[2][0] - s[0][0]) == 0]
print("1. (released pair, seventh cell c, nodes of the other six on L_c) with >= 3 nodes:")
for rel in combinations(G, 2):
    A = [x for x in G if x not in rel]
    for c in A:
        T = set(A) - {c}
        pairs = [tuple(sorted(set(l) - {c})) for l in lines if c in l and set(l) - {c} <= T]
        if len(pairs) >= 3:
            print("   released", rel, " c =", c, " nodes from pairs", pairs)

u, v = symbols('u v')
f = lambda x: x * (x**2 - 1)
phi = lambda x: (x**2 + 1)**2 / (4 * f(x))
print("2. 7a: numerator of phi(u) + phi(v):")
num, den = fraction(together(phi(u) + phi(v)))
print("   ", factor_list(expand(num), gaussian=True))
print("3. 7b: numerator of 2 phi(u) - phi(v) - 1:")
num, den = fraction(together(2 * phi(u) - phi(v) - 1))
fl = factor_list(expand(num), gaussian=True)
print("   ", fl)
# the zero curve in the X-coordinates (X_A, X_B) = (phi(u), phi(v)) is X_B = 2 X_A - 1, the graph of a Moebius
# map that does NOT preserve the branch set {0, 1, -1, oo} of x on E: its images are
X = symbols('X')
img = {b: (2 * b - 1) for b in (0, 1, -1)}
print("   X -> 2X - 1 maps 0, 1, -1, oo to", img, "and oo: so the branch set is not preserved")
# genus of {(P,Q) in E x E : x(Q) = 2 x(P) - 1}: (Z/2)^2-cover of P^1_x branched where x(P) in {0,+-1,oo}
# (inertia (1,0)) or 2x-1 in {0,+-1,oo} (inertia (0,1)); combined inertia at x = -1:(1,0), 0:(1,1), 1/2:(0,1),
# 1:(1,1), oo:(1,1): five branch points, r = 2 -> genus 1 - 4 + 5 = 2
print("   zero curve of the seventh factor on E x E (before doubling): genus", 1 - 4 + 5)
