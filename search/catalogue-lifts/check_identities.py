"""Exact checks of section 6 of REPORT.md and of the omitted_cell field of prior/heights/curves.json.
Plain SymPy, seconds:  .venv/bin/python -B search/catalogue-lifts/check_identities.py
Writes omitted_cell_check.json (catalogue id, field omitted_cell, true non-square cells).
"""
import json
import os

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
m, S, D, p, s, d = sp.symbols('m S D p s d')
M, T, Z = m ** 2, S ** 2, D ** 2
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
prod8 = sp.prod([m + i * S + j * D for i, j in CELLS if (i, j) != (0, 0)])
side = (M - T) * (M - Z)
corner = (M + T - Z) ** 2 - 4 * M * T
FAM = {
    'a': dict(Q2=D**4 - 2*D**2*S**2 + 6*D**2*m**2 + S**4 + 6*S**2*m**2 - 3*m**4,
              Q1=2*(m**2 - D**2 - 3*S**2)*(3*m**2 + S**2 - D**2), Q0=(m**2 + 3*S**2 - D**2)**2, disc=48),
    'b': dict(Q2=9*D**4 - 2*D**2*S**2 - 10*D**2*m**2 + 9*S**4 - 10*S**2*m**2 + 5*m**4,
              Q1=-2*(3*D**4 + 2*D**2*S**2 - 4*D**2*m**2 + 3*S**4 - 4*S**2*m**2 + m**4),
              Q0=(m**2 - S**2 - D**2)**2, disc=-16),
}
J0 = -D**4 + 2*D**2*S**2 - 6*D**2*m**2 - S**4 - 6*S**2*m**2 + 3*m**4
J1 = D**4 - 2*D**2*S**2 - 2*D**2*m**2 + S**4 - 2*S**2*m**2 + 5*m**4
P0 = D**2*S**2 - D**2*m**2 - S**2*m**2 + 2*m**4


def zero(e):
    return sp.expand(e) == 0


def main():
    checks = []
    for name, f in FAM.items():
        Qp = p**2 * f['Q2'] + p * f['Q1'] + f['Q0']
        checks.append(('disc %s = %d prod8' % (name, f['disc']), zero(f['Q1']**2 - 4*f['Q0']*f['Q2'] - f['disc']*prod8)))
        if name == 'a':
            checks.append(('a side', zero(4*p*(p-2)*side + Qp - ((p-1)*M + (p-3)*T + (p+1)*Z)**2)))
            checks.append(('a corner', zero(3*p*(p-2)*corner + Qp - (M + (3-2*p)*T + (2*p-1)*Z)**2)))
        else:
            checks.append(('b side', zero(4*p*(5*p-2)*side + Qp - ((5*p-1)*M + (1-3*p)*(T+Z))**2)))
            checks.append(('b corner', zero(p*(5*p-2)*corner - Qp + (M + (2*p-1)*(T+Z))**2)))
    checks.append(('corner product', zero(sp.prod([m + i*S + j*D for i in (-1, 1) for j in (-1, 1)]) - corner)))
    checks.append(('J0 = -Q2a (p = oo)', zero(J0 + FAM['a']['Q2'])))
    Qb = lambda v: FAM['b']['Q2'] * v**2 + FAM['b']['Q1'] * v + FAM['b']['Q0']
    checks.append(('J1 = 4 F_b(1/2)', zero(4 * Qb(sp.Rational(1, 2)) - J1)))
    checks.append(('2m^4 - m^2(S^2+D^2) + S^2D^2 = (9/4) F_b(1/3)', zero(sp.Rational(9, 4) * Qb(sp.Rational(1, 3)) - P0)))
    w = sp.Symbol('w')
    p1 = sp.expand(m**4 + S**4 + D**4 - m**2*S**2 - m**2*D**2 - S**2*D**2)
    split = sp.expand((D**2 + w*S**2 + w**2*m**2) * (D**2 + w**2*S**2 + w*m**2))
    checks.append(('p = 1 member splits over Q(w), w^2 + w + 1 = 0',
                   sp.rem(sp.Poly(split - p1, w), sp.Poly(w**2 + w + 1, w)).is_zero))
    for c, ok in checks:
        print('%-55s %s' % (c, 'OK' if ok else 'FAIL'))

    cat = json.load(open(os.path.join(ROOT, 'prior/heights/curves.json')))['curves']
    out = []
    for c in cat:
        if not c.get('omitted_cell') or not c.get('equation'):
            continue
        F = sp.sympify(c['equation'].replace('^', '**'), locals={'m': m, 'S': S, 'D': D})
        bad = []
        for i, j in CELLS:
            r = sp.expand(F.subs(m, -(i * s + j * d)).subs({S: s, D: d}))
            if r != 0 and any(e % 2 for _, e in sp.factor_list(r)[1]):
                bad.append([i, j])
        out.append({'id': c['id'], 'omitted_cell_field': c['omitted_cell'], 'nonsquare_cells': bad,
                    'consistent': bad in ([], [c['omitted_cell']])})
    json.dump(out, open(os.path.join(HERE, 'omitted_cell_check.json'), 'w'), indent=1)
    print('omitted_cell inconsistent for', sum(not o['consistent'] for o in out), 'of', len(out), 'entries')


if __name__ == '__main__':
    main()
