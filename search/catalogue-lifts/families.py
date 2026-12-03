"""The two even families of quartics of the earlier attack (omitted centre), explicitly.

F_p = p^2 Q2 + p Q1 + Q0 (coefficients quadratic in p, even in m, S, D).  This script
  * prints Q2, Q1, Q0 and the discriminant Q1^2 - 4 Q0 Q2 in p (exact, SymPy);
  * checks that the discriminant is a constant times the product of the eight non-centre
    cell forms (so p is a rational function on the eight-square surface without the
    centre, over Q(sqrt(48)) resp. Q(sqrt(-16)));
  * lists the members at the special parameters of the earlier attack (with p = infinity),
    factors the reducible ones over Q, and writes family_members.json (input of
    run_catalogue.py): the irreducible factors over Q, with a generic sample member.
Run from the repository root (seconds): .venv/bin/python -B search/catalogue-lifts/families.py
"""
import json
import os

import sympy as sp

m, S, D, p = sp.symbols('m S D p')
HERE = os.path.dirname(os.path.abspath(__file__))
FAMILIES = {
    'fam113276': 'D^4*(p^2 + 2*p + 1) + D^2*S^2*(-2*p^2 + 4*p - 6) + D^2*m^2*(6*p^2 - 8*p - 2)'
                 ' + S^4*(p^2 - 6*p + 9) + S^2*m^2*(6*p^2 - 16*p + 6) + m^4*(-3*p^2 + 6*p + 1)',
    'fam119883': 'D^4*(9*p^2 - 6*p + 1) + D^2*S^2*(-2*p^2 - 4*p + 2) + D^2*m^2*(-10*p^2 + 8*p - 2)'
                 ' + S^4*(9*p^2 - 6*p + 1) + S^2*m^2*(-10*p^2 + 8*p - 2) + m^4*(5*p^2 - 2*p + 1)',
}
# special parameters of the earlier attack (quartic_omit_checks_4.out) and p = infinity;
# the irrational ones (roots of p^2 - 2p - 1/3, p^2 - 2p/5 + 1/5) are treated in pencils.sage
SPECIAL = {'fam113276': [sp.oo, 0, 1, 2, -1, 3, 5], 'fam119883': [sp.oo, 0, 1, sp.Rational(2, 5),
                                                                   sp.Rational(1, 2), sp.Rational(1, 3), 5]}
EIGHT = [m + i * S + j * D for i in (-1, 0, 1) for j in (-1, 0, 1) if (i, j) != (0, 0)]


def member(F, val):
    if val is sp.oo:
        return sp.Poly(F, p).coeff_monomial(p ** 2)
    return sp.expand(F.subs(p, val))


def main():
    loc = {'m': m, 'S': S, 'D': D, 'p': p}
    out = []
    for name, s in FAMILIES.items():
        F = sp.expand(sp.sympify(s.replace('^', '**'), locals=loc))
        P = sp.Poly(F, p)
        Q2, Q1, Q0 = (P.coeff_monomial(p ** e) for e in (2, 1, 0))
        disc = sp.factor(Q1 ** 2 - 4 * Q0 * Q2)
        const = sp.cancel((Q1 ** 2 - 4 * Q0 * Q2) / sp.prod(EIGHT))
        assert const.is_Rational, const
        print(name)
        print('  Q2 =', sp.factor(Q2))
        print('  Q1 =', sp.factor(Q1))
        print('  Q0 =', sp.factor(Q0))
        print('  disc_p =', disc, '  = %s * prod of the eight non-centre cell forms' % const)
        for val in SPECIAL[name]:
            G = member(F, val)
            fl = sp.factor_list(G, m, S, D)
            facs = [f for f, e in fl[1]]
            print('  p = %-5s: %s' % (val, ' * '.join('(%s)^%d' % (f, e) for f, e in fl[1])))
            for n, f in enumerate(facs):
                tag = '%s-p%s-f%d' % (name, str(val).replace('/', '_'), n)
                out.append({'id': tag, 'family': 'even family member (omitted centre)',
                            'equation': str(sp.expand(f)).replace('**', '^'),
                            'omitted_cell': [0, 0], 'source': 'families.py',
                            'parameter': str(val), 'multiplicity_in_member': fl[1][n][1]})
    json.dump({'curves': out}, open(os.path.join(HERE, 'family_members.json'), 'w'), indent=1)
    print(len(out), 'curves written to family_members.json')


if __name__ == '__main__':
    main()
