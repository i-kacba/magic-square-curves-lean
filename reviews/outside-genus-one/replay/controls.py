"""Replay of Theorem G1E, planted-curve control: transport the nine forms by an affine NON-symmetry g of the plane,
  g: x = a X + b Y + e0,  y = c X + d Y + f0,
eta'_i = g^* eta_i (regular on the transported surface, whose special lines are g^{-1}(special lines) and whose
curves of genus <= 1 lie over g^{-1}(centre line, alpha = 0, beta = 0)).  The squeeze is run on a line in the
(X, Y) plane with the ORIGINAL list of 13 special points.  Expected (if the pipeline is not vacuous): the upper
bound D_p is unchanged, the lower bounds at the original special points collapse, and the non-special part of the
gcd sits exactly at the 12 points L cap g^{-1}(affine special lines), with the multiplicity pattern of sec. 4.2.

Usage: python3 controls.py c1 c0 a b e0 c d f0 [--primes=p] [--out=file.json]"""
import json
import sys
from fractions import Fraction as Fr
from math import comb

import certify_line
import minors
import mylib
import upper
from slopes import LINES

XY = mylib.XY


def transported_A(a, b, e0, c, d, f0):
    names, Qs = mylib.load_Q()
    A = mylib.A_polys(Qs)
    X, Y = XY.gens()
    gx, gy = a * X + b * Y + e0, c * X + d * Y + f0
    # gamma[m][k] = coeff of p^k q^(24-k) in (a p + b q)^m (c p + d q)^(24-m)
    gamma = []
    for m in range(25):
        co = [0] * 25
        for i in range(m + 1):            # (a p)^i (b q)^(m-i)
            for j in range(24 - m + 1):   # (c p)^j (d q)^(24-m-j)
                co[i + j] += comb(m, i) * a ** i * b ** (m - i) * comb(24 - m, j) * c ** j * d ** (24 - m - j)
        gamma.append(co)
    out = []
    for Ak in A:
        comp = [Am.compose(gx, gy) if not Am.is_zero() else Am for Am in Ak]
        new = []
        for k in range(25):
            s = XY.from_dict({})
            for m in range(25):
                if gamma[m][k] and not comp[m].is_zero():
                    s = s + gamma[m][k] * comp[m]
            new.append(s)
        out.append(new)
    Ax = [[p.derivative('x') for p in row] for row in out]
    Ay = [[p.derivative('y') for p in row] for row in out]
    return out, Ax, Ay


def moved_points(c1, c0, a, b, e0, c, d, f0):
    """x-coordinates (in X) of L: Y = c1 X + c0 meeting g^{-1}(l) for the 12 affine special lines l."""
    names = ['x=0', 'x=1', 'x=-1', 'y=0', 'y=1', 'y=-1', 'x+y=0', 'x+y=2', 'x+y=-2', 'alpha=0', 'alpha=beta',
             'alpha=-beta']
    pts = []
    for nm, (la, lb, k) in zip(names, LINES):
        # la x + lb y = k with x = aX + bY + e0, y = cX + dY + f0, Y = c1 X + c0
        coefX = la * (a + b * c1) + lb * (c + d * c1)
        const = la * (b * c0 + e0) + lb * (d * c0 + f0)
        pts.append(('g^-1(%s)' % nm, Fr(k - const, coefX)))
    return pts


def main(argv):
    c1, c0, a, b, e0, c, d, f0 = map(int, argv[:8])
    primes = [2013265921]
    outf = None
    for x in argv[8:]:
        if x.startswith('--primes='):
            primes = [int(v) for v in x.split('=')[1].split(',')]
        elif x.startswith('--out='):
            outf = x.split('=', 1)[1]
    assert a * d - b * c != 0
    AA = transported_A(a, b, e0, c, d, f0)
    out = certify_line.run(c1, c0, primes, 8675309, True, True, AA=AA, label='TRANSPORTED by g=(%d,%d,%d;%d,%d,%d)' % (a, b, e0, c, d, f0))
    certify_line.show(out)
    # orders of the mod-p gcd at the moved special points
    rows = minors.rows_on_line(c1, c0, AA)
    UC = [minors.ucoeffs(M) for M in minors.minors(rows, minors.my_C())]
    mp = moved_points(c1, c0, a, b, e0, c, d, f0)
    print('moved special points on L:', [(n, str(s)) for n, s in mp])
    for p in primes:
        Rs, _ = upper.resultants_modp(UC, p)
        smod = [(n, s.numerator * pow(s.denominator, -1, p) % p) for n, s in mp]
        rep = upper.gcd_report(Rs, smod, p)
        print('mod %d, at the MOVED points: (ord R01, ord R02, ord gcd)' % p)
        for n, v in rep['points'].items():
            print('   %-18s %s' % (n, v))
        print('   gcd degree %d = moved affine total %d + remaining %d; D_p = %d' % (
            rep['deg_gcd_affine'], rep['special_affine_total'], rep['nonspecial_degree'], rep['D_p']))
        out['moved'] = rep
    if outf:
        with open(outf, 'w') as fh:
            json.dump(out, fh, default=str)


if __name__ == '__main__':
    main(sys.argv[1:])
