"""Verify the 7h fibre and the special values of its dual conic pencil."""
from itertools import combinations, product

import sympy as sp


cells = tuple(c for c in product(range(-1, 2), repeat=2) if c not in ((0, 0), (1, 1)))
tangent = ((-1, 0), (-1, 1), (0, -1), (1, -1))
free = tuple(c for c in cells if c not in tangent)
v = {c: sp.Matrix([1, *c]) for c in cells}
s, t, lam = sp.symbols("s t lam")
param = sp.Matrix([
    207*t*t + 354*t*s - 49*s*s,
    657*t*t + 414*t*s - 47*s*s,
    -1314*t*t + 900*t*s - 98*s*s,
])

# Write the root coordinates over Q(i,sqrt(2)) and check their ruling.
x = sp.I * sp.sqrt(2) * (15*t + s)
y = 2 * sp.I * (21*t - 5*s)
z = 39*t - 7*s
w = sp.sqrt(2) * (33*t - s)
roots = (x, y, z, w)
assert all(sp.expand(a*a - v[c].dot(param)) == 0 for a, c in zip(roots, tangent))
assert sp.expand(2*x*x - y*y - 2*z*z + w*w) == 0
assert sp.Matrix([[a.coeff(s), a.coeff(t)] for a in map(sp.expand, roots)]).rank() == 2
assert sp.Matrix([[f.coeff(s, 2), f.coeff(s*t), f.coeff(t, 2)] for f in param]).det()

# The sign orbit gives four distinct lines parameterised by each ruling.
rulings = (set(), set())
for signs in product((-1, 1), repeat=3):
    a, b, c, d = (roots[0], *(sign * root for sign, root in zip(signs, roots[1:])))
    square = sp.Matrix([[a+c, d+b], [d-b, -2*(a-c)]])
    assert sp.expand(square.det()) == 0
    ratios = (square[1, 0] / square[0, 0], square[0, 1] / square[0, 0])
    const = [which for which, ratio in enumerate(ratios) if not sp.simplify(sp.diff(ratio, t))]
    assert len(const) == 1
    axis = const[0]
    rulings[axis].add(sp.simplify(ratios[axis].subs({s: 1, t: 0})))
assert tuple(map(len, rulings)) == (4, 4)
print("7h ruling parameters:", [sorted(r, key=str) for r in rulings])

odd_places = {}
for cell in free:
    poly = v[cell].dot(param)
    roots_affine = set(sp.solve(poly.subs(s, 1), t))
    assert len(roots_affine) == 2
    odd_places[cell] = roots_affine
    print(f"free cell {cell}: {sp.factor(poly)}")
first, second, third = odd_places.values()
assert len(first | second | third) == 4
assert sorted(len(a & b) for a, b in combinations(odd_places.values(), 2)) == [0, 1, 1]
assert not (first & second & third)
# All three odd-place vectors are independent, and are supported on free forms.
assert first ^ second ^ third and len({frozenset(first), frozenset(second), frozenset(third)}) == 3
genus = 1 - 8 + 8 * len(first | second | third) // 4
delta = 2 * (8 // 4)
assert (genus, delta, 2*genus - 2 + 2*delta - 8) == (1, 4, 0)

dual = sp.Matrix([
    [4-4*lam, 2-lam, 2-lam],
    [2-lam, 2*lam, 2],
    [2-lam, 2, 2*lam],
])
assert all(sp.expand(v[c].dot(dual * v[c])) == 0 for c in tangent)
primal = dual.adjugate()
target = sp.Matrix([[657, -225, -225], [-225, 49, 113], [-225, 113, 49]])
assert target.det()
ratio = primal[0, 0].subs(lam, sp.Rational(32, 41)) / target[0, 0]
assert primal.subs(lam, sp.Rational(32, 41)) == ratio * target
assert sp.expand(param.dot(target * param)) == 0
triple_points = [v[a].cross(v[b]) for a, b, c in combinations(cells, 3) if v[a].cross(v[b]).dot(v[c]) == 0]
assert all(p.dot(target * p) for p in triple_points)
degenerate = set(sp.solve(dual.det(), lam))
assert degenerate == {0, sp.Rational(4, 5), 1}
dual_inf = dual.diff(lam)
assert dual_inf.det()
primal_inf = dual_inf.adjugate()

tangencies = []
crossings = []
for cell in free:
    assert v[cell].dot(dual_inf * v[cell])
    tangencies.append(set(sp.solve(v[cell].dot(dual * v[cell]), lam)) - degenerate)
for a, b in combinations(free, 2):
    p = v[a].cross(v[b])
    assert p.dot(primal_inf * p)
    crossings.append(set(sp.solve(p.dot(primal * p), lam)) - degenerate)
assert v[free[0]].cross(v[free[1]]).dot(v[free[2]])
assert tangencies == [set(), {2}, {2}]
assert crossings == [{sp.Rational(32, 41)}, {sp.Rational(32, 41)}, {sp.Rational(9, 5)}]
print("7h dual pencil: degenerate at 0, 4/5, 1; tangencies", tangencies, "crossings", crossings)

# A free transverse contact at an ordinary two-line crossing can be smooth
# on each lifted component if the other (tangent) cell is nonfree.
a, b = (-1, 0), (0, 1)
contact = set(sp.solve(v[a].dot(dual * v[b]), lam)) - degenerate
assert contact == {sp.Rational(1, 2)}
p = v[a].cross(v[b])
assert [c for c in cells if not v[c].dot(p)] == [a, b]
assert p.dot(primal.subs(lam, sp.Rational(1, 2)) * p) == 0
print("smooth branch at free contact:", a, b, "lambda", contact, "plane point", tuple(p))
