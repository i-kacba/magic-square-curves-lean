"""Recompute the nine-square elimination and test the dual curves over QQ."""
import json
from pathlib import Path

from sage.all import QQ, PolynomialRing

coefficients = json.loads(
    Path("nine/genus-one/data/explicit_forms.json").read_text()
)["tau_P9"]
K = PolynomialRing(QQ, ("u", "p", "a"), order="lex")
u, p, a = K.gens()
b = p*a - u
edge = (1 - a*a)*(1 - b*b)
corner = (1 - (a+b)**2)*(1 - (a-b)**2)
# Evaluate the flag numerator at (x,w) = ((1,a,b),(u,-p,1)).
numerator = sum(c*a**i*b**j*u**k*(-p)**l for (_, i, j), (k, l, _), c in coefficients)
g, remainder = numerator.quo_rem(edge)
assert remainder == 0 and g.degree(a) == 5
m = u**3 - u + a*p - a*p**3
f = (u*u - 1)*(u*u - 3*p*p) + 2*a*u*p*(p*p-1)


def derivative(s):
    return g.derivative(a)*(s.derivative(p) + a*s.derivative(u)) - (
        g.derivative(p) + a*g.derivative(u)
    )*s.derivative(a)


# Clear the logarithmic derivative, using the product rule before elimination.
h = f*corner*(4*edge*derivative(m) + m*derivative(edge)) - (
    m*edge*(3*corner*derivative(f) + f*derivative(corner))
)
assert h.degree(a) == 15
print("Eliminating a", flush=True)
raw = g.resultant(h, a)
assert raw and raw.degree(a) == 0 and raw.total_degree() == 178
T = PolynomialRing(QQ, ("p", "u"))
p, u = T.gens()
drop_a = K.hom([u, p, T.zero()], T)
result = drop_a(raw)
print("degree", result.total_degree(), "terms", len(result.dict()), flush=True)
factors = list(result.factor())
expected_lines = {
    u: 1, p: 7, p-1: 21, p+1: 21,
    u-1: 13, u+1: 13, u-p: 13, u+p: 13,
}
for sign in (-1, 1):
    for offset in (-1, 1):
        expected_lines[u + sign*p + 2*offset] = 3
        expected_lines[u + 2*sign*p + offset] = 3


def monic(q):
    return q / q.lc()


assert {monic(q): e for q, e in factors if q.degree() == 1} == {
    monic(q): e for q, e in expected_lines.items()
}
assert sorted((q.degree(), e) for q, e in factors if q.degree() > 1) == [(8, 1), (44, 1)]
for q, exponent in sorted(factors, key=lambda pair: pair[0].degree()):
    if q.degree() == 1:
        print(monic(q), exponent)
        continue
    rp, ru = q.derivative(p), q.derivative(u)
    assert ru != 0
    # Horner evaluation of ru**5*g(-rp/ru), reducing at each step.
    value, power = T.zero(), T.one()
    for k in range(5, -1, -1):
        ck = drop_a(g.coefficient({a: k}))
        value = (value*(-rp) + ck*power) % q
        power = (power*ru) % q
    assert value != 0
    print("Nonlinear factor", q.degree(), "terms", len(q.dict()), "fails dual-leaf test")
