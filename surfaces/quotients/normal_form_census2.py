"""Census of the curves b = f(a) and a = g(b), f, g of degree 2, in the conic-
parametrised normal form of 7b (PART3.md, section 3).

Model (PART2.md, Proposition 12): X_7b is birational to the bidouble cover of
P^1_a x P^1_b given by sqrt(F1), sqrt(F2), F1 = P(Q-1)+1, F2 = 2(P-1)(Q-1)+1,
P = p(a)^2, Q = q(b)^2, p(a) = (a^2-2a-1)/(a^2+1), q(b) = (b^2-2b+2)/(b^2-2).
For a curve parametrised birationally by one coordinate the branch number of
Lemma 6 is the number of points (with infinity) where F1 or F2 has odd order.

Prefilter: for a prime l, reducing F1, F2 mod l can only merge odd roots (and
never splits a root), so the branch number computed mod l is a lower bound;
curves with the mod-l bound > 4 are skipped.  Survivors get the exact count
over Q and a degeneracy test (repeated or zero entries along the curve).

Run:  python normal_form_census2.py MODE BOUND PART NPARTS
  MODE = 'b_of_a' (b = f(a)) or 'a_of_b' (a = g(b)); coefficients in [-BOUND, BOUND];
  the coefficient tuples are split into NPARTS slices, PART in 0..NPARTS-1.
"""
import sys
from itertools import product
from math import gcd

import flint

Z = flint.fmpz_poly
PRIMES = [10007, 10009]

DEGENERATE = [(1, i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)] + \
    [(0, 1, 0), (0, 0, 1), (0, 1, -1), (0, 1, 1), (0, 1, -2), (0, 1, 2), (0, 2, -1), (0, 2, 1)]


def forms(pn, pd, bn, bd):
    """F1, F2 (as polynomials in the parameter) from p = pn/pd and b = bn/bd."""
    qn, qd = bn * bn - 2 * bn * bd + 2 * bd * bd, bn * bn - 2 * bd * bd
    P, Pd, Q, Qd = pn * pn, pd * pd, qn * qn, qd * qd
    return P * (Q - Qd) + Pd * Qd, 2 * (P - Pd) * (Q - Qd) + Pd * Qd, (P, Pd, Q, Qd)


def plane(P, Pd, Q, Qd):
    a1, a2, b1, b2 = (1, -1, -1), (1, 0, -1), (1, 1, 0), (1, 1, 1)
    l1 = [Pd * x - P * y for x, y in zip(a1, a2)]
    l2 = [Qd * x - Q * y for x, y in zip(b1, b2)]
    return [l1[1] * l2[2] - l1[2] * l2[1], l1[2] * l2[0] - l1[0] * l2[2], l1[0] * l2[1] - l1[1] * l2[0]]


def odd_set_exact(f, fdeg):
    _, facs = f.factor()
    s = {tuple(int(x) for x in g.coeffs()) for g, e in facs if e % 2}
    if (fdeg - f.degree()) % 2:
        s.add('inf')
    return s


def bnum(s):
    return sum(1 if x == 'inf' else len(x) - 1 for x in s)


def lower_bound_mod(F1, F2, fdeg, l):
    tot = set()
    for F in (F1, F2):
        g = flint.nmod_poly([int(c) % l for c in F.coeffs()], l)
        if g == 0:
            return 0
        _, facs = g.factor()
        for h, e in facs:
            if e % 2:
                tot.add(tuple(int(x) for x in h.coeffs()))
        if (fdeg - g.degree()) % 2:
            tot.add('inf')
    return bnum(tot)


def main():
    MODE, BOUND, PART, NPARTS = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    t = Z([0, 1])
    rng = range(-BOUND, BOUND + 1)
    seen = 0
    hist = {}
    hits = []
    for idx, co in enumerate(product(rng, repeat=6)):
        if idx % NPARTS != PART:
            continue
        k, l, m, n, o, r = co
        num = Z([m, l, k])
        den = Z([r, o, n])
        if den == 0 or num == 0:
            continue
        g = 0
        for c in co:
            g = gcd(g, c)
        if g != 1:
            continue
        # normalise the overall sign: first non-zero coefficient positive
        first = next(c for c in co if c != 0)
        if first < 0:
            continue
        if num.gcd(den).degree() > 0 or max(num.degree(), den.degree()) != 2:
            continue
        seen += 1
        if MODE == 'b_of_a':
            pn, pd = t * t - 2 * t - 1, t * t + 1
            bn, bd = num, den
            # homogeneous degree-2 forms in t: pad to formal degree 2 is automatic
            F1, F2, data = forms(pn, pd, bn, bd)
        else:
            # a = g(b): p(a) with a = num/den -> pn = num^2 - 2 num den - den^2, pd = num^2 + den^2
            pn, pd = num * num - 2 * num * den - den * den, num * num + den * den
            bn, bd = t, Z([1])
            F1, F2, data = forms(pn, pd, bn, bd)
        fdeg = 12
        lb = min(lower_bound_mod(F1, F2, fdeg, ll) for ll in PRIMES)
        if lb > 4:
            hist['>4 (mod-l filter)'] = hist.get('>4 (mod-l filter)', 0) + 1
            continue
        s = odd_set_exact(F1, fdeg) | odd_set_exact(F2, fdeg)
        b = bnum(s)
        hist[b] = hist.get(b, 0) + 1
        if b <= 4:
            pt = plane(*data)
            deg = any(c0 * pt[0] + c1 * pt[1] + c2 * pt[2] == 0 for c0, c1, c2 in DEGENERATE)
            hits.append((co, b, deg))
            print('HIT', MODE, co, 'b =', b, 'degenerate =', deg, flush=True)
    print(f"# {MODE} bound {BOUND} part {PART}/{NPARTS}: {seen} curves; histogram {sorted(hist.items(), key=str)}")
    print(f"# hits: {len(hits)}, non-degenerate: {sum(1 for h in hits if not h[2])}")


if __name__ == '__main__':
    main()
