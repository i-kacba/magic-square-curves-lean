"""2-adic and 3-adic board filter for plane curves (PART3.md section 5).

By Theorem L of `seven/marks/PART2.md` (refereed), a rational point of the plane lifts to a
non-degenerate board 2-adically (3-adically) iff S/m and D/m lie in 8 Z_2 (3 Z_3).  So a plane curve
F = 0 can carry a non-degenerate rational board only if F(1, 8s, 8d) = 0 has a solution in Z_2^2 and
F(1, 3s, 3d) = 0 one in Z_3^2.  This script decides solubility for an integral form F:
  - it searches solutions modulo p^k (p = 2, 3) by lifting digit by digit, k up to K;
  - a solution mod p^k with a partial derivative of p-adic valuation v < k/2 lifts (Hensel), which
    certifies solubility; no solution mod p^k certifies insolubility.

Run: .venv/bin/python -I search/low-degree/adic_filter.py   (applies it to every curve of the census)
"""
import json
import os
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
m, S, D = sp.symbols('m S D')


def solutions_mod(f, p, k, scale):
    """All (s, d) mod p^k with f(1, scale*s, scale*d) = 0 mod p^k, by lifting from mod p."""
    poly = sp.Poly(sp.expand(f.subs({m: 1, S: scale * sp.Symbol('s'), D: scale * sp.Symbol('d')})),
                   sp.Symbol('s'), sp.Symbol('d'))
    terms = [(int(c), e) for e, c in zip(poly.monoms(), poly.coeffs())]

    def val(s, d, mod):
        return sum(c * pow(s, e[0], mod) * pow(d, e[1], mod) for c, e in terms) % mod

    sols = [(s, d) for s in range(p) for d in range(p) if val(s, d, p) == 0]
    mod = p
    for _ in range(1, k):
        nmod = mod * p
        new = []
        for s, d in sols:
            for a in range(p):
                for b in range(p):
                    s2, d2 = s + a * mod, d + b * mod
                    if val(s2, d2, nmod) == 0:
                        new.append((s2, d2))
        sols = new
        mod = nmod
        if not sols or len(sols) > 20000:
            break
    return sols, mod, terms


def valuation(n, p):
    if n == 0:
        return 10 ** 9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def soluble(f, p, scale, K=12):
    sols, mod, terms = solutions_mod(f, p, K, scale)
    if not sols:
        return False, 'no solution mod %d' % mod
    # Hensel certificate: some solution with a small partial derivative
    k = round(__import__('math').log(mod, p))
    for s, d in sols[:2000]:
        ds = sum(c * e[0] * s ** (e[0] - 1) * d ** e[1] for c, e in terms if e[0] > 0)
        dd = sum(c * e[1] * s ** e[0] * d ** (e[1] - 1) for c, e in terms if e[1] > 0)
        v = min(valuation(ds, p), valuation(dd, p))
        if 2 * v < k:
            return True, 'Hensel lift from (%d, %d) mod %d' % (s, d, mod)
    return None, 'undecided at modulus %d (%d solutions)' % (mod, len(sols))


def primitive(F):
    P = sp.Poly(sp.expand(F), m, S, D)
    den = sp.ilcm(1, 1, *[sp.Rational(c).q for c in P.coeffs()])
    P = sp.Poly(sp.expand(F * den), m, S, D)
    g = sp.igcd(*[int(c) for c in P.coeffs()]) if len(P.coeffs()) > 1 else int(P.coeffs()[0])
    return sp.expand(P.as_expr() / g)


def main():
    curves = []
    lines = json.load(open(os.path.join(HERE, 'census_lines.json')))['records']
    for r in lines:
        if r['k'] in (7, 8) and not r['degenerate']:
            a, b, c = r['curve']['equation']
            curves.append(('line', r['curve']['equation_text'], a * m + b * S + c * D, r['mask'], r['k']))
    conics = json.load(open(os.path.join(HERE, 'census_conics.json')))['records']
    for r in conics:
        if r.get('k') in (7, 8):
            M = r['curve']['matrix']
            X = [m, S, D]
            F = sum(M[3 * i + j] * X[i] * X[j] for i in range(3) for j in range(3))
            curves.append(('conic', r['curve']['equation'], F, r['mask'], r['k']))
    phi = (m**2 + 4*m*S - 3*S**2 - D**2)**2 - 8*S**2*((m - S)**2 - D**2)
    curves.append(('quartic', 'Phi', phi, '.XX/X.X/XXX', 7))
    quintic = m*(m + S)**4 - 2*D**2*(m**3 + 4*m**2*S + 5*m*S**2 + 2*S**3) + D**4*(5*m + 4*S)
    curves.append(('quintic', 'marks 7d quintic', quintic, '7d', 7))
    out = []
    seen = set()
    for kind, name, F, mask, k in curves:
        F = primitive(F)
        key = str(F)
        if key in seen:
            continue
        seen.add(key)
        r2 = soluble(F, 2, 8)
        r3 = soluble(F, 3, 3)
        F100 = int(F.subs({m: 1, S: 0, D: 0}))
        out.append({'kind': kind, 'curve': name, 'F': str(F), 'F(1,0,0)': F100,
                    '2-adic': r2[0], '2-adic_note': r2[1], '3-adic': r3[0], '3-adic_note': r3[1]})
    passing = [o for o in out if o['2-adic'] is not False and o['3-adic'] is not False]
    with open(os.path.join(HERE, 'adic_filter.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    print('curves tested:', len(out), 'passing both local filters (or undecided):', len(passing))
    for o in passing:
        print('  ', o['kind'], o['curve'], o['F(1,0,0)'], o['2-adic_note'], '|', o['3-adic_note'])


if __name__ == '__main__':
    main()
