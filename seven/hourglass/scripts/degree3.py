"""The degree-3 profiles of profiles.py, solved by hand-reduced equations (hourglass track; exact).

(1,3): u2 = f(u1), deg f = 3, f(oo) = 0, f(1) = 1, f(w) = w, f(w^2) = w^2, all unramified, and over each of
0, 1, w, w^2 the other fibre point is double.  Since f(oo) = 0 simply, f = P/Q with deg P = 2, deg Q = 3, and the
fibre over 0 is {oo} + a double point, so P = (u - r)^2 after scaling.  The three value conditions fix Q up to
lambda (u^3 - 1).  The remaining conditions: for c in {1, w, w^2}, (P - c Q)/(u - c) is a square (discriminant 0).
(3,1): u1 = f(u2), deg f = 3, f(0) = oo, f(1) = 1, f(w) = w, f(w^2) = w^2, unramified there, and over each of
oo, 1, w, w^2 the other fibre point is double.  Over oo: Q = u (u - r)^2; P cubic with the three value conditions,
P = P0 + lambda (u^3 - 1); conditions: (P - c Q)/(u - c) a square for c in {1, w, w^2}.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/degree3.py
"""
from sympy import symbols, expand, sqrt, I, Rational, discriminant, resultant, factor, Poly, interpolate, simplify, div, nsimplify, solve, groebner

u, r, lam = symbols('u r lam')
w = Rational(-1, 2) + sqrt(3) * I / 2

def interp(vals):
    # quadratic through (1, v1), (w, vw), (w^2, vw2)
    a0, a1, a2 = symbols('a0 a1 a2')
    eqs = [a0 + a1 * x + a2 * x**2 - v for x, v in zip([1, w, w**2], vals)]
    s = solve(eqs, [a0, a1, a2], dict=True)[0]
    return expand(s[a0] + s[a1] * u + s[a2] * u**2)

def conditions(P, Q):
    eqs = []
    for c in [1, w, w**2]:
        F = Poly(expand(P - c * Q), u)
        co = [expand(x) for x in F.all_coeffs()]      # degree 3: a3 u^3 + a2 u^2 + a1 u + a0
        while len(co) < 4: co.insert(0, 0)
        a3, a2, a1, a0 = co
        # synthetic division by (u - c): q2 = a3, q1 = a2 + c q2, q0 = a1 + c q1, remainder a0 + c q0
        q2 = a3; q1 = expand(a2 + c * q2); q0 = expand(a1 + c * q1)
        assert expand(a0 + c * q0) == 0
        eqs.append(expand(q1**2 - 4 * q2 * q0))
    return eqs

for label in ("(1,3)", "(3,1)"):
    if label == "(1,3)":
        P = expand((u - r)**2)
        Q0 = interp([P.subs(u, x) / x for x in [1, w, w**2]])  # Q(x) = P(x)/x for x = 1, w, w^2
        Q = expand(Q0 + lam * (u**3 - 1))
    else:
        Q = expand(u * (u - r)**2)
        P0 = interp([x * Q.subs(u, x) for x in [1, w, w**2]])  # P(x) = x Q(x)
        P = expand(P0 + lam * (u**3 - 1))
    eqs = conditions(P, Q)
    G = groebner([expand(e) for e in eqs], lam, r, order='lex', extension=True) if False else None
    # eliminate lam with resultants, then intersect
    R12 = factor(resultant(eqs[0], eqs[1], lam))
    R13 = factor(resultant(eqs[0], eqs[2], lam))
    print(label, "resultant (conditions 1,2) in r:", R12)
    print(label, "resultant (conditions 1,3) in r:", R13)
    common = Poly(R12, r).gcd(Poly(R13, r)) if R12 != 0 and R13 != 0 else None
    print(label, "common factor in r:", common)

# numerical check of common roots (the EX-domain gcd above is not reliable): roots of R12, test R13 and the
# three conditions with a common lambda.
import numpy as np
from sympy import lambdify, N, Poly as SPoly
for label in ("(1,3)", "(3,1)"):
    if label == "(1,3)":
        P = expand((u - r)**2)
        Q0 = interp([P.subs(u, x) / x for x in [1, w, w**2]]); Q = expand(Q0 + lam * (u**3 - 1))
    else:
        Q = expand(u * (u - r)**2)
        P0 = interp([x * Q.subs(u, x) for x in [1, w, w**2]]); P = expand(P0 + lam * (u**3 - 1))
    eqs = conditions(P, Q)
    R12 = expand(resultant(eqs[0], eqs[1], lam))
    coeffs = [complex(N(c)) for c in SPoly(R12, r).all_coeffs()]
    roots = np.roots(coeffs)
    found = 0
    for rv in roots:
        # lambda candidates from eqs[0] (polynomial in lam)
        e0 = SPoly(expand(eqs[0].subs(r, rv)), lam)
        lams = np.roots([complex(N(c)) for c in e0.all_coeffs()])
        for lv in lams:
            vals = [abs(complex(N(e.subs({r: rv, lam: lv})))) for e in eqs]
            if max(vals) < 1e-6 * (1 + abs(lv))**4:
                found += 1
                print(label, "candidate r =", rv, "lambda =", lv, "residuals", vals)
    print(label, "common solutions found:", found)

# exact version of the gcd test: resultants as polynomials over Q(sqrt -3); no common root in r means no solution
# with r finite (r = oo was excluded: it makes f ramified at the point over oo).
from sympy import QQ, sqrt as _sqrt, together, fraction
from sympy import I as _I
Kf = QQ.algebraic_field(_sqrt(3), _I)   # coefficients lie in Q(zeta12) after clearing denominators
for label in ("(1,3)", "(3,1)"):
    if label == "(1,3)":
        P = expand((u - r)**2)
        Q0 = interp([P.subs(u, x) / x for x in [1, w, w**2]]); Q = expand(Q0 + lam * (u**3 - 1))
    else:
        Q = expand(u * (u - r)**2)
        P0 = interp([x * Q.subs(u, x) for x in [1, w, w**2]]); P = expand(P0 + lam * (u**3 - 1))
    eqs = conditions(P, Q)
    Rs = []
    for k in (1, 2):
        num, den = fraction(together(resultant(eqs[0], eqs[k], lam)))
        Rs.append(SPoly(expand(num), r, domain=Kf))
    g = Rs[0].gcd(Rs[1])
    print(label, "EXACT gcd over Q(sqrt 3, i) of the two resultants: degree", g.degree(), g)
