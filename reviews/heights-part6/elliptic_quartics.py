"""Compute the genera of the three elliptic all-square quartics from their function fields."""

from sage.all import FunctionField, PolynomialRing, QQ


K = FunctionField(QQ, "x")
x = K.gen()
y = PolynomialRing(K, "y").gen()
cases = [
    ("J0", 3*(1-x**2)*(x**2+3)),
    ("J1", (x**2-5)*(x**2-1)),
    ("third quartic", (x**2-2)*(x**2-1)),
]
for name, radicand in cases:
    # Each radicand has four simple geometric roots, proving absolute
    # irreducibility before asking Sage for the genus.
    pol = radicand.numerator()
    assert pol.degree() == 4 and pol.gcd(pol.derivative()) == 1
    F = K.extension(y**2-radicand, "w")
    genus = F.genus()
    assert genus == 1
    print(name, genus)
