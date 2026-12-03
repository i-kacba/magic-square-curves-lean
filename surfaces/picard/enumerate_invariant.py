"""Enumerate classes of small degree in the Galois-invariant curve lattice of X~_A
(REPORT.md, section G).

A geometrically irreducible curve D over Q of arithmetic genus p_a has its class in NS^Gal with
  K.D = d,  D^2 = 2 p_a - 2 - d.
For smooth rational curves D^2 = -2 - d, for smooth genus-one curves D^2 = -d.  We list all classes
of the lattice of inv_<NAME>.json with 1 <= d <= DMAX and these numerics, and keep those that meet
every known Galois orbit of curves non-negatively (an irreducible curve that is not one of them must).
The positive definite form used is 8(-D^2 + (K.D)^2/8) (Hodge index).

Usage: python enumerate_invariant.py NAME DMAX   (runs gp, writes enum_<NAME>.txt)
"""
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    name, dmax = sys.argv[1], int(sys.argv[2])
    inv = json.load(open(os.path.join(HERE, f'inv_{name}.json')))
    G = [[Fraction(x) for x in row] for row in inv['gram']]
    n = len(G)
    assert all(x.denominator == 1 for row in G for x in row), 'Gram matrix not integral'
    k = [Fraction(x) for x in inv['K']]
    assert all(x.denominator == 1 for x in k), 'K not in the lattice basis'
    curves = inv['curves']
    E = [[Fraction(x) for x in c['coords']] for c in curves]
    assert all(x.denominator == 1 for e in E for x in e)
    gp = []
    gp.append('default(parisizemax, "2G");')
    gp.append('G = ' + 'Mat([' + ';'.join(','.join(str(int(x)) for x in row) for row in G) + ']);')
    gp.append('k = [' + ','.join(str(int(x)) for x in k) + ']~;')
    gp.append('E = Mat([' + ';'.join(','.join(str(int(x)) for x in e) for e in E) + ']);')
    gp.append('Gk = G*k; Q = -8*G + Gk*Gk~;')
    gp.append('EG = E*G;')
    gp.append(f'B = 8*(2+{dmax}) + {dmax}^2;')
    gp.append('cnt = 0; surv = List();')
    # a class survives if it is non-negative on every known orbit E, except possibly on E = D itself
    gp.append('Et = E~;')
    gp.append('forqfvec(v, Q, B, my(kd = Gk~*v, u = v); if (kd < 0, u = -v; kd = -kd); '
              f'if (kd >= 1 && kd <= {dmax}, my(s = u~*G*u); '
              'if (s == -2-kd || s == -kd, cnt++; my(w = EG*u, bad = 0, self = 0); '
              'for (j = 1, #w, if (w[j] < 0, if (Et[,j] == u, self = j, bad = 1))); '
              'if (!bad, listput(surv, [kd, s, self, u~])))));')
    gp.append('print("classes with the numerics (rational or genus one), d <= ' + str(dmax) + ': ", cnt);')
    gp.append('print("non-negative on all known orbits: ", #surv);')
    gp.append('for (i = 1, #surv, my(t = surv[i]); print("d = ", t[1], "  D^2 = ", t[2], "  known orbit index (0 = new): ", t[3], "  coords ", t[4]));')
    gp.append('quit;')
    with tempfile.NamedTemporaryFile('w', suffix='.gp') as f:
        f.write('\n'.join(gp) + '\n')
        f.flush()
        gpbin = os.environ.get('GP', 'gp')
        res = subprocess.run([gpbin, '-q', f.name], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    open(os.path.join(HERE, f'enum_{name}.txt'), 'w').write(res.stdout + res.stderr)
    print(res.stdout[-3000:], res.stderr[-2000:])
    # known orbits with these numerics, for comparison
    for idx, c in enumerate(curves, 1):
        d = Fraction(c['K_deg']); s2 = Fraction(c['self'])
        if 1 <= d <= dmax and (s2 == -2 - d or s2 == -d):
            print('known orbit', idx, c['label'], 'size', c['size'], 'K.D =', d, 'D^2 =', s2)


if __name__ == '__main__':
    main()
