# Item 3 of PART2: Q(sqrt 3)-points on the genus-one lifts of Carlson's conic on 7b (Bremner's configuration).
# Component model over K = Q(sqrt 3) (corrected with kappa_0, see pencils.json):
#     z1^2 = 2(3t^2 - 6tu + 4u^2),   z2^2 = 8u^2 - 3t^2.
# Steps: (1) parametrise the conic z2^2 = 8u^2 - 3t^2 over K and write the curve as y^2 = q(s);
#        (2) Jacobian E over K, its 2-torsion, ranks via the twists over Q and Simon's 2-descent over K;
#        (3) search for K-points of y^2 = q(s) with s = (a + b r)/c, r = sqrt 3.
# Run:  sage search/linear-sections/carlson_7b_qsqrt3.sage [H]
import sys, json, os
H = int(sys.argv[1]) if len(sys.argv) > 1 else 40
K.<r> = QuadraticField(3)
R.<s> = K[]
# conic z2^2 + (r t)^2 = 8 u^2 has the K-point (z2, r t, u) = (2, 2, 1), i.e. t = 2/r, u = 1.
# lines through it: (z2, X, u) = (2, 2, 1) + k*(a, b, 0) ... use the standard parametrisation of x^2 + y^2 = 8 w^2
# from the point (2, 2, 1): (x, y, w) = (2(s^2 - 2s - 1) ... ) obtained by intersecting with y - 2 = s (x - 2).
# lines X - 2 = s (x - 2) through (x, X, w) = (2, 2, 1) on x^2 + X^2 = 8 w^2
kk = -(4 + 4*s) / (1 + s**2)
den = 1 + s**2
xz, XX, ww = R((2 + kk) * den), R((2 + s*kk) * den), R(den)
assert xz**2 + XX**2 - 8*ww**2 == 0
z2 = xz; tt = XX / r; uu = ww
q = 2*(3*tt**2 - 6*tt*uu + 4*uu**2)
q = R(q)
print('q(s) =', q, ' factor:', q.factor())
# Jacobian
# invariants of the binary quartic -> Jacobian y^2 = x^3 - 27 I x - 27 J
a, b, c, d, e = [q[4 - i] for i in range(5)]
I = 12*a*e - 3*b*d + c**2
J = 72*a*c*e + 9*b*c*d - 27*a*d**2 - 27*e*b**2 - 2*c**3
E = EllipticCurve(K, [-27*I, -27*J])
print('E over K:', E.a_invariants(), 'j =', E.j_invariant())
print('2-torsion over K:', len(E.two_division_polynomial().roots()))
lo, hi, gens = E.simon_two_descent(lim1=5, lim3=50, limtriv=10)
print('Simon two-descent over K: rank bounds', lo, hi, 'gens', gens)
# search for points on y^2 = q(s), s = (A + B r)/C
found = []
for C in range(1, H + 1):
    for A in range(-H, H + 1):
        for B in range(-H, H + 1):
            if gcd(gcd(A, B), C) != 1:
                continue
            sv = (A + B*r) / C
            v = q(sv)
            if v == 0 or v.is_square():
                found.append((A, B, C, str(v)))
                break
        if found:
            break
    if found:
        break
print('search H =', H, 'points:', found[:5])
out = {'q': str(q), 'q_factor': str(q.factor()), 'E': [str(x) for x in E.a_invariants()],
       'two_torsion_over_K': len(E.two_division_polynomial().roots()), 'simon': [int(lo), int(hi)],
       'search_height': H, 'points': found[:5]}
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), 'carlson_7b_qsqrt3.json'), 'w'), indent=1)
