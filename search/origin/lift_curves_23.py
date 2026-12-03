"""Elliptic curves that can occur as lifts of two-line quartics, if the lift has good reduction outside 2, 3.

The lift of a curve of Proposition O6 (REPORT.md) is Y: z1^2 = x^2 + a, z2^2 = x^2 + b, isomorphic to
E_{a,b}: y^2 = X (X + a)(X + b), which has full rational 2-torsion.  The three curves found have
(a, b) = (1, 9), (1, -8), (4, 2), of conductors 48, 24, 64.  An elliptic curve over Q with full rational
2-torsion and good reduction outside {2, 3} is a twist by d in <-1, 2, 3> of y^2 = x (x + a)(x + b) with
a, b, b - a units at all primes > 3, i.e. (after scaling) a solution of the unit equation u + v = w in
coprime 3-smooth integers: 1 + 1 = 2, 1 + 2 = 3, 1 + 3 = 4, 1 + 8 = 9 (the complete list).  This script
lists these curves up to isomorphism with conductor, torsion and rank (PARI ellrank).

Run:  python search/origin/lift_curves_23.py        (seconds; writes lift_curves_23.json)
"""
import json
import os

import cypari2

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    pari = cypari2.Pari()
    seen = {}
    for (a, b) in ((1, -1), (1, 3), (1, 4), (1, 9)):          # one lambda = b/a from each of the 4 orbits
        for d in (1, -1, 2, -2, 3, -3, 6, -6):
            E = pari.ellinit([0, d * (a + b), 0, d * d * a * b, 0])
            key = tuple(int(c) for c in list(pari.ellminimalmodel(E))[:5])
            if key in seen:
                continue
            r = pari.ellrank(E)
            seen[key] = {'model': 'y^2 = %d x (x + %d)(x + %d)' % (d, a, b), 'minimal': list(key),
                         'conductor': int(pari.ellglobalred(E)[0]),
                         'torsion': [int(o) for o in pari.elltors(E)[1]],
                         'rank_bounds': [int(r[0]), int(r[1])]}
    recs = sorted(seen.values(), key=lambda v: (v['conductor'], v['minimal']))
    for v in recs:
        n = v['conductor']
        while n % 2 == 0:
            n //= 2
        while n % 3 == 0:
            n //= 3
        assert n == 1
        print(v['conductor'], v['minimal'], v['torsion'], v['rank_bounds'], v['model'])
    pos = [v for v in recs if v['rank_bounds'][0] >= 1]
    und = [v for v in recs if v['rank_bounds'][0] != v['rank_bounds'][1]]
    print('%d curves; %d of rank >= 1; %d undecided' % (len(recs), len(pos), len(und)))
    found = {'Omega': [0, 1, 0, -24, 36], 'Omega2': [0, -1, 0, -24, -36], 'Omega3': [0, 0, 0, -4, 0]}
    for name, key in found.items():
        (v,) = [w for w in recs if w['minimal'] == key]
        print(name, 'lift:', v['model'], 'conductor', v['conductor'], 'rank', v['rank_bounds'])
    with open(os.path.join(HERE, 'lift_curves_23.json'), 'w') as fh:
        json.dump(recs, fh, indent=1)


if __name__ == '__main__':
    main()
