"""The two even families on the eight-square surface X_8c (all cells but the centre).

1. Generic members: for several rational p, the lift data on X_8c and the principal even
   subsets E with their constants kappa_E (f_E = kappa_E h_E^2).  The principal subgroup is
   the same for all smooth members (the lift is a finite etale cover of a smooth proper
   family over the open set of smooth members, so the number of geometric components of the
   fibres is locally constant); kappa_E varies with p and is identified as a function of p.
2. Special members with an irrational parameter (genus 2, over Q(sqrt 3) and Q(i)) and the
   conic components of the member p = 1 (over Q(sqrt -3)): lift data over the number field
   (lifts_nf.py).
Run from the repository root:
  sage-python -u search/catalogue-lifts/pencils.py
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, NumberField, PolynomialRing, squarefree_part, factor  # noqa: E402
from lifts_core import Curve, lift_record, CELLS, R3, cell_sets  # noqa: E402
from lifts_nf import CurveNF, lift_record_nf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FAM = {
    'fam113276': 'D^4*(p^2 + 2*p + 1) + D^2*S^2*(-2*p^2 + 4*p - 6) + D^2*m^2*(6*p^2 - 8*p - 2)'
                 ' + S^4*(p^2 - 6*p + 9) + S^2*m^2*(6*p^2 - 16*p + 6) + m^4*(-3*p^2 + 6*p + 1)',
    'fam119883': 'D^4*(9*p^2 - 6*p + 1) + D^2*S^2*(-2*p^2 - 4*p + 2) + D^2*m^2*(-10*p^2 + 8*p - 2)'
                 ' + S^4*(9*p^2 - 6*p + 1) + S^2*m^2*(-10*p^2 + 8*p - 2) + m^4*(5*p^2 - 2*p + 1)',
}
A8c = tuple(c for c in CELLS if c != (0, 0))
Rp = PolynomialRing(QQ, 'm,S,D,p')


def member(name, pval, ring=R3):
    F = Rp(FAM[name].replace('^', '**'))
    m, S, D, p = Rp.gens()
    return ring(F(*ring.gens(), pval)) if ring is not R3 else R3(F(R3.gen(0), R3.gen(1), R3.gen(2), pval))


def generic(out):
    for name in FAM:
        rows = []
        for pval in [QQ(5), QQ(7), QQ(-3), QQ(11), QQ(1) / 7, QQ(-5) / 3, QQ(13)]:
            C = Curve(member(name, pval), '%s p=%s' % (name, pval))
            r = lift_record(C, A8c)
            prin = []
            n = 1 << 8
            for mask in range(1, n):
                E = tuple(c for k, c in enumerate(A8c) if mask >> k & 1)
                if len(E) % 2:
                    continue
                res = C.principal(E)
                if res and res[0]:
                    prin.append((E, res[1]))
            rows.append({'p': str(pval), 'g_B': C.genus, 'k': r['k'], 'b': r['b'], 'genus': r['genus'],
                         'components': r['components'], 'field': r['field'],
                         'principal': [[list(map(list, E)), kap] for E, kap in prin]})
            print(name, 'p =', pval, 'g_B', C.genus, 'k', r['k'], 'b', r['b'], 'genus', r['genus'],
                  'comps', r['components'], r['field'], flush=True)
            for E, kap in prin:
                print('    E =', E, 'kappa =', kap, '=', factor(kap) if kap not in (1, -1) else kap, flush=True)
        out['generic'][name] = rows


def special(out):
    x = PolynomialRing(QQ, 'x').gen()
    cases = []
    K3 = NumberField(x ** 2 - 3, 'r3')
    r3 = K3.gen()
    for sgn in (1, -1):
        cases.append(('fam113276', K3, 1 + sgn * 2 / r3, 'p = 1 %s 2/sqrt(3)' % ('+' if sgn > 0 else '-')))
    Ki = NumberField(x ** 2 + 1, 'i')
    i = Ki.gen()
    for sgn in (1, -1):
        cases.append(('fam119883', Ki, (1 + sgn * 2 * i) / 5, 'p = (1 %s 2i)/5' % ('+' if sgn > 0 else '-')))
    for name, K, pv, label in cases:
        RK = PolynomialRing(K, 'm,S,D')
        F = Rp(FAM[name].replace('^', '**'))
        G = F(*RK.gens(), pv)
        C = CurveNF(G, K, label)
        recs = [lift_record_nf(C, A) for A in cell_sets()]
        mins = {n: min(r['genus'] for r in recs if r['n_cells'] == n) for n in (9, 8, 7, 6)}
        r8 = [r for r in recs if tuple(map(tuple, r['cells'])) == A8c][0]
        print(name, label, 'g_B', C.genus, 'min genus 9/8/7/6', [mins[n] for n in (9, 8, 7, 6)],
              'on X_8c: k', r8['k'], 'b', r8['b'], 'genus', r8['genus'], flush=True)
        out['special'].append({'family': name, 'parameter': label, 'field': str(K.polynomial()),
                               'g_B': C.genus, 'min_genus': mins, 'X_8c': r8,
                               'seven_cell_min': sorted([r for r in recs if r['n_cells'] == 7],
                                                        key=lambda r: r['genus'])[:3]})
    # p = 1: (D^2 + w S^2 + w^2 m^2)(conjugate), w a primitive cube root of unity
    Kw = NumberField(x ** 2 + x + 1, 'w')
    w = Kw.gen()
    RK = PolynomialRing(Kw, 'm,S,D')
    m, S, D = RK.gens()
    G = D ** 2 + w * S ** 2 + w ** 2 * m ** 2
    C = CurveNF(G, Kw, 'p=1 conic')
    recs = [lift_record_nf(C, A) for A in cell_sets()]
    mins = {n: min(r['genus'] for r in recs if r['n_cells'] == n) for n in (9, 8, 7, 6)}
    print('p = 1 conic D^2 + w S^2 + w^2 m^2 over Q(w): min genus 9/8/7/6', [mins[n] for n in (9, 8, 7, 6)],
          flush=True)
    out['special'].append({'family': 'both', 'parameter': 'p = 1, conic D^2 + w S^2 + w^2 m^2',
                           'field': 'x^2 + x + 1', 'g_B': 0, 'min_genus': mins})


if __name__ == '__main__':
    out = {'generic': {}, 'special': []}
    generic(out)
    json.dump(out, open(os.path.join(HERE, 'pencils.json'), 'w'), indent=1, default=str)
    special(out)
    json.dump(out, open(os.path.join(HERE, 'pencils.json'), 'w'), indent=1, default=str)
