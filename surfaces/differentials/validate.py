"""Validation of symdiff.py on the nine-square surface (9a).

1. Carlson's omega_4 (trivial character, m = 4), written as N = Ntilde'(x; w) * prod_c l_c over prod_c l_c^2 with
   Ntilde' = (1/3) x . (grad A(w) x grad B(w)), satisfies every line and node condition, and the regular space
   is exactly its span (dimension bound 1 modulo p plus this explicit element).
2. The dimension sums over all 256 characters for m = 2..6 agree with the independent scan of Carlson's repository
   (p18_retest: d0 = 0, 1, 16, 12, 226; regular = 0, 0, 1, 0, 0): run `scan.py 9a "2 3 4 5 6"`.
Run: python3 -B validate.py   (about a minute)
"""
import numpy as np
import sympy as sp

from symdiff import CELLS, P_DEFAULT, Problem, bounds, matmul_mod, rows_from, solve

p = P_DEFAULT
A = list(CELLS)
T = ()
m = 4
prob = Problem(A, m, 10, p)
dl, dr, K = solve(prob, A, T, m, p)
print(f"9a, trivial character, m = 4: unknowns {len(prob.mons)}, dim after line conditions <= {dl}, regular <= {dr}")
assert (dl, dr) == (6, 1)

x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
c0, c1, c2 = sp.symbols("c0 c1 c2")
Af = c1 * (c1**2 - c0**2)
Bf = c2 * (c2**2 - c0**2)
gA = [sp.diff(Af, v) for v in (c0, c1, c2)]
gB = [sp.diff(Bf, v) for v in (c0, c1, c2)]
cr = [gA[1] * gB[2] - gA[2] * gB[1], gA[2] * gB[0] - gA[0] * gB[2], gA[0] * gB[1] - gA[1] * gB[0]]
Ntp = sp.expand((x0 * cr[0] + x1 * cr[1] + x2 * cr[2]).subs({c0: w0, c1: w1, c2: w2}, simultaneous=True) / 3)
# Ntilde' agrees with Carlson's printed numerator divided by m, modulo x . w
from_paper = (x0**2 * w0**4 - x1**2 * w1**4 - x2**2 * w2**4 - 3 * (x1**2 + x2**2) * w1**2 * w2**2
              - 4 * x1 * x2 * w1 * w2 * (w1**2 + w2**2) + 3 * x0**2 * w1**2 * w2**2)
rem = sp.reduced(sp.expand(3 * from_paper - x0 * 3 * Ntp), [x0 * w0 + x1 * w1 + x2 * w2], x0, x1, x2, w0, w1, w2)[1]
print("Carlson's N~ = m * Ntilde' modulo x.w:", rem == 0)
assert rem == 0
N = sp.expand(3 * Ntp * sp.prod([x0 + i * x1 + j * x2 for (i, j) in CELLS]))  # integer coefficients
# normal form modulo x.w (no monomial divisible by x0 w0), then the coordinate vector
G = sp.groebner([x0 * w0 + x1 * w1 + x2 * w2], x0, w0, x1, x2, w1, w2, order="lex")
Nn = G.reduce(N)[1]
Pn = sp.Poly(Nn, x0, x1, x2, w0, w1, w2)
idx = {(al, be): i for i, (al, be) in enumerate(prob.mons)}
vec = np.zeros(len(prob.mons), dtype=np.int64)
for mon, cf in Pn.terms():
    key = ((mon[0], mon[1], mon[2]), (mon[3], mon[4], mon[5]))
    q = sp.Rational(cf)
    vec[idx[key]] = (int(q.p) * pow(int(q.q), -1, p)) % p
rows = np.concatenate([rows_from(C, bounds(ch, A, T, m)) for ch, C in zip(prob.charts, prob.coeffs)], axis=0)
res = matmul_mod(rows, vec.reshape(-1, 1), p)
ok = not res.any()
print("omega_4 satisfies all line and node conditions:", ok)
assert ok
print("validate: all assertions passed")
