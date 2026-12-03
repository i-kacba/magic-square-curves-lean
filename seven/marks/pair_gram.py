#!/usr/bin/env python3
"""Pair Gram identity of REPORT.md section 2 on a seven-square board.

For two complete rows i != j of a primitive board (m, S, D), the marks
P_i = (m + iS, r_i1 r_i2 r_i3) on y^2 = x^3 - D^2 x satisfy, with X = x/D,
  2<P_i,P_j> = sum_v A_v + (xi(P_i+P_j) - xi(P_i-P_j))/2,
  A_v = 1/4 log(max(1,|X(P_i+P_j)|_v) / max(1,|X(P_i-P_j)|_v)),
and |A_p| = kappa_p(S) log p at odd p, |A_2| = (v2(S) - 2 + v2(i-j))/2 log 2.
This script computes every term exactly (local terms from the exact abscissae of
P_i +- P_j; xi by its series in floating point), checks the two local laws, and compares
the sum with PARI's pairing (PARI's two-point ellheight is 2<.,.> in our normalisation).
It then evaluates the dependence inequality (D) of the report.
Run: nice -n 19 .venv/bin/python -B seven/marks/pair_gram.py
"""
from fractions import Fraction as F
from math import gcd, isqrt, log
import cypari2

pari = cypari2.Pari()


def vp(q, p):
    q = F(q)
    if q == 0:
        return 10**9
    a, b, v = q.numerator, q.denominator, 0
    while a % p == 0:
        a //= p; v += 1
    while b % p == 0:
        b //= p; v -= 1
    return v


def xi_inf(X):
    """Archimedean correction sum_l 4^{-l-1} log(1 + w_l^2), w = min(|X|, 1/|X|)."""
    w, tot = min(abs(float(X)), 1 / abs(float(X))), 0.0
    for l in range(60):
        tot += 4.0 ** (-l - 1) * log(1 + w * w)
        w = 4 * w * (1 - w * w) / (1 + w * w) ** 2
    return tot


def check(m, S, D, i, j):
    cells = {(a, b): m + a * S + b * D for a in (-1, 0, 1) for b in (-1, 0, 1)}
    assert gcd(gcd(m, S), D) == 1
    E = pari.ellinit([0, 0, 0, -D * D, 0])
    pts = []
    for r in (i, j):
        x = m + r * S
        y = 1
        for b in (-1, 0, 1):
            c = cells[(r, b)]
            assert isqrt(c) ** 2 == c > 0
            y *= isqrt(c)
        assert y * y == x * (x * x - D * D)
        pts.append([x, y])
    Pp = pari.elladd(E, pts[0], pts[1])
    Pm = pari.ellsub(E, pts[0], pts[1])
    Xp, Xm = F(str(Pp[0])) / D, F(str(Pm[0])) / D
    s2 = vp(S, 2)
    # finite places: all primes dividing numerators/denominators of Xp, Xm
    primes = set()
    for q in (Xp, Xm):
        for n in (q.numerator, q.denominator):
            for f in pari.factor(abs(n))[0]:
                primes.add(int(f))
    total = 0.0
    for p in sorted(primes):
        Ap = 0.25 * (max(0, -vp(Xp, p)) - max(0, -vp(Xm, p))) * log(p)
        total += Ap
        if p == 2:
            expect = 0.5 * (s2 - 2 + vp(i - j, 2)) * log(2)
        else:
            mx = max(min(vp(S, p), vp(m + b * D, p)) for b in (-1, 0, 1))
            expect = 0.5 * max(0, vp(S, p) - mx) * log(p)
        assert abs(abs(Ap) - expect) < 1e-9, (p, Ap, expect)
    # primes not seen have A_p = 0; check kappa_p vanishes there for p | S
    for f in pari.factor(abs(S))[0]:
        f = int(f)
        if f not in primes:
            mx = max(min(vp(S, f), vp(m + b * D, f)) for b in (-1, 0, 1))
            assert vp(S, f) - mx <= 0, f
    Ainf = 0.25 * log(max(1, abs(float(Xp))) / max(1, abs(float(Xm))))
    total += Ainf + 0.5 * (xi_inf(Xp) - xi_inf(Xm))
    pari_val = float(pari.ellheight(E, pts[0], pts[1]))
    print(f"rows {i},{j}: 2<P_i,P_j> from local terms = {total:.12f}, PARI = {pari_val:.12f}")
    assert abs(total - pari_val) < 1e-9
    # dependence inequality (D)
    gi, gj = gcd(m + i * S, D), gcd(m + j * S, D)
    GS = 1
    for b in (-1, 0, 1):
        g = gcd(abs(S), m + b * D)
        GS = GS * g // gcd(GS, g)
    KS = 0.5 * log(abs(S) / GS)
    c = 5 / 6 - 0.5 * vp(i - j, 2)
    lhs = (log((m + i * S) / gi) * log((m + j * S) / gj)) ** 0.5
    rhs = KS + 0.5 * log(2 * (2 * m + (i + j) * S) / (abs(i - j) * abs(S))) - c * log(2)
    print(f"  (D): sqrt(log(M_i/g_i) log(M_j/g_j)) = {lhs:.4f} vs bound {rhs:.4f}:",
          "pair independent by (D)" if lhs > rhs else "inequality does not decide")


if __name__ == "__main__":
    check(425**2, -41496, 138600, 0, 1)      # Bremner-Sallows, rows 0 and 1
