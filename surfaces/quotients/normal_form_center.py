"""Curves through the centre of the Theorem L discs in the conic-parametrised normal form of 7b
(PART4.md, section 3).  The centre (1 : 0 : 0) of the 2-adic and 3-adic balls is (P, Q) = (1, 1);
its preimages in the (a, b)-model are a in {-1, 0, 1, oo}, b in {2, 0, 1, oo}, permuted
transitively by the sign automorphisms of X_7b (p -> -p, t1 -> -t1 on the conic p^2 + t1^2 = 2,
and the same for q), which preserve branch numbers.  So it suffices to take curves through
(a, b) = (0, 0).  Every such curve meets both balls (near the centre), so it passes the filter
of Theorem L; the question is its branch number.

Modes (integer coefficients in [-BOUND, BOUND], primitive, up to sign):
  deg1  : b = l a / (o a + r)                       (bidegree (1,1) through (0,0))
  deg2b : b = (k a^2 + l a) / (n a^2 + o a + r)     (bidegree (2,1))
  deg2a : a = (k b^2 + l b) / (n b^2 + o b + r)     (bidegree (1,2))
Run:  python normal_form_center.py MODE BOUND PART NPARTS
"""
import sys
from itertools import product
from math import gcd

import flint

from normal_form_census2 import DEGENERATE, PRIMES, Z, bnum, forms, lower_bound_mod, odd_set_exact, plane


def main():
    mode, bound, part, nparts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    t = Z([0, 1])
    rng = range(-bound, bound + 1)
    nfree = 3 if mode == 'deg1' else 5
    seen, hist, hits = 0, {}, []
    for idx, co in enumerate(product(rng, repeat=nfree)):
        if idx % nparts != part:
            continue
        g = 0
        for c in co:
            g = gcd(g, c)
        if g != 1 or next(c for c in co if c != 0) < 0:
            continue
        if mode == 'deg1':
            l, o, r = co
            num, den = Z([0, l]), Z([r, o])
        else:
            k, l, n, o, r = co
            num, den = Z([0, l, k]), Z([r, o, n])
        if num == 0 or den == 0 or r == 0 or num.gcd(den).degree() > 0:
            continue
        if max(num.degree(), den.degree()) < 1:
            continue
        seen += 1
        if mode in ('deg1', 'deg2b'):
            pn, pd = t * t - 2 * t - 1, t * t + 1
            F1, F2, data = forms(pn, pd, num, den)
        else:
            pn, pd = num * num - 2 * num * den - den * den, num * num + den * den
            F1, F2, data = forms(pn, pd, t, Z([1]))
        fdeg = 8 if mode == "deg1" else 12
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
            print('HIT', mode, co, 'b =', b, 'degenerate =', deg, flush=True)
    print(f"# {mode} bound {bound} part {part}/{nparts}: {seen} curves; histogram {sorted(hist.items(), key=str)}")
    print(f"# hits: {len(hits)}, non-degenerate: {sum(1 for h in hits if not h[2])}")


if __name__ == '__main__':
    main()
