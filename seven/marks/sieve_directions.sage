# Exclusion of genus-<=1 "fixed-twist" curves through the Bremner-Sallows board in EVERY
# direction (REPORT.md, item 4, Proposition 4).
#
# If the translate C = (G1, G2) + {(aQ', bQ')} of E x E (E = E_154, G1, G2 the Mordell-Weil
# basis, a and b coprime) had a lift of genus <= 1 to the seven-square surface, that lift
# would be an elliptic curve E' through the board's rational point with a 2-isogeny
# psi: E' -> C = E onto the Q'-coordinate. Since psi(E'(Q)) contains 2E(Q), the seventh
# cell would be a rational square (or zero) at every point Q' = 2R, R in E(Q):
#    (*)  h(P0 + 4aR, P1 + 4bR) in Q^2 u {0},    h(A, B) = 2x(A) - x(B) - 154,
# where P0 = 2G1, P1 = 2G2. Reducing at a good prime p: for every R in the image
# Gamma_p of E(Q) in E(F_p), the value of h at the reduced points, when both are finite
# and the value is non-zero, must be a square in F_p. This depends on (a, b) only modulo
# the exponent e_p of Gamma_p. We list the set B_p of residues (a, b) mod e_p that pass,
# and then test whether some coprime (a, b) can pass at all chosen primes at once.
#
# Usage: sage sieve_directions.sage PMAX
import sys
pmax = Integer(sys.argv[1])
n = 154
E = EllipticCurve([-n^2, 0])
G1, G2 = E(-98, 1176), E(350, 5880)
P0, P1 = 2*G1, 2*G2
results = []
for p in prime_range(5, pmax):
    if n % p == 0:
        continue
    Ep = E.change_ring(GF(p))
    g1, g2 = Ep(G1), Ep(G2)
    p0, p1 = Ep(P0), Ep(P1)
    # the image Gamma_p of E(Q) = <G1, G2> + E[2]; 4R kills E[2], so <g1, g2> suffices
    Gam = set()
    o1, o2 = g1.order(), g2.order()
    for i in range(o1):
        for j in range(o2):
            Gam.add(i*g1 + j*g2)
    e = lcm([R.order() for R in Gam])
    Gam = list(Gam)
    def passes(a, b):
        for R in Gam:
            A, B = p0 + 4*a*R, p1 + 4*b*R
            if A.is_zero() or B.is_zero():
                continue
            v = 2*A[0] - B[0] - n
            if v != 0 and not v.is_square():
                return False
        return True
    Bp = [(a, b) for a in range(e) for b in range(e) if passes(a, b)]
    # residues compatible with gcd(a, b) = 1: not both divisible by a prime factor of e
    coprime = [(a, b) for a, b in Bp if gcd(gcd(a, b), e) == 1]
    results.append((p, e, len(Gam), len(Bp), len(coprime)))
    print("p", p, "exponent", e, "|Gamma_p|", len(Gam), "passing residues", len(Bp),
          "of which coprime-compatible", len(coprime), coprime[:8], flush=True)
    if not coprime:
        print("=> every coprime direction (a, b) is excluded by the prime", p)
        break
