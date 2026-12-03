#!/usr/bin/env python3
"""Find the fourth relation constant on the elliptic quartic Phi."""

from sage.all import FunctionField, PolynomialRing, QQ, squarefree_part


K = FunctionField(QQ, "s")
s = K.gen()
d = PolynomialRing(K, "d").gen()
phi = (1+4*s-3*s*s-d*d)**2-8*s*s*((1-s)**2-d*d)
L = K.extension(phi.monic(), "D")
D = L.gen()

# One line from each of the four half-hyperplane classes.
f = (1-s)*(1-s-D)*(1-D)*(1+s-D)
places = f.divisor().list()
assert all(e % 2 == 0 for _, e in places)
half_divisor = sum((e//2)*P for P, e in places)
basis = (-half_divisor).basis_function_space()
assert len(basis) == 1
h = basis[0]
constant = QQ(f/h**2)
assert f == constant*h**2
print("fourth relation square root up to scalar", h)
print("fourth relation constant", constant)
print("fourth relation square class", squarefree_part(constant.numerator()*constant.denominator()))
