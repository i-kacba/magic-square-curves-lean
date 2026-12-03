"""Task 1: reproduce Michaud-Rodgers' curves on the magic hourglass surface H exactly.

H = X_A for A = all cells except (-1,1), (1,-1) (the two side cells of the middle row); in the
dissertation's letters
    a b c          (1,0)  (-1,-1) (0,1)
      d      =            (0,0)
    e f g          (0,-1) (1,1)   (-1,0)
Run:  .venv/bin/python search/linear-sections/mr_hourglass.py   (about 1 minute; exact).
Writes search/linear-sections/mr_hourglass.json.
"""
import itertools
import json
import os

import sympy as sp
import cypari2

from ls_common import (CELLS, lform, m, S, D, relations, sqfree_class, F2_span_classes, HERE,
                       config_name, board_picture)

pari = cypari2.Pari()
pari.allocatemem(300 * 10**6, silent=True)

LET = {'a': (1, 0), 'b': (-1, -1), 'c': (0, 1), 'd': (0, 0), 'e': (0, -1), 'f': (1, 1), 'g': (-1, 0)}
A_H = sorted(LET.values())
out = {'configuration': config_name(A_H), 'board': board_picture(A_H), 'cells_by_letter': LET}

a, b, d, al, t, u = sp.symbols('a b d alpha t u')


def check_point_on_XA(xs, A, relmods):
    """xs: dict cell -> expression. Check sum lam_c x_c^2 == 0 mod the given relations."""
    res = []
    for lam in relations(A):
        e = sp.expand(sum(lam[c] * xs[c] ** 2 for c in lam))
        for r in relmods:
            e = sp.rem(sp.expand(e), r[0], r[1]) if r is not None else e
        res.append(sp.simplify(e))
    return res


# ---------------------------------------------------------------- 1. the conic of eq. (13)-(14)
xs = {LET['a']: a, LET['b']: b, LET['c']: a + b, LET['d']: d,
      LET['e']: al * (a - b), LET['f']: al * (2 * a + b), LET['g']: al * (a + 2 * b)}
conic_eq = sp.Rational(2, 3) * (a**2 + a * b + b**2) - d**2
ok = []
for lam in relations(A_H):
    e = sp.expand(sum(lam[c] * xs[c] ** 2 for c in lam))
    e = sp.expand(e.subs(al**2, sp.Rational(1, 3)))
    e = sp.expand(e.subs(d**2, sp.Rational(2, 3) * (a**2 + a * b + b**2)))
    ok.append(e == 0)
assert all(ok), ok
# plane image: m = x_d^2, S = x_a^2 - m, D = x_c^2 - m
mm = sp.Rational(2, 3) * (a**2 + a * b + b**2)
SS = sp.expand(a**2 - mm)
DD = sp.expand((a + b)**2 - mm)
img_plus = sp.expand(4 * (SS**2 + SS * DD + DD**2) - 3 * mm**2)
img_minus = sp.expand(4 * (SS**2 - SS * DD + DD**2) - 3 * mm**2)
out['MR_conic'] = {
    'equations': 'x_c = x_a + x_b, x_e = alpha(x_a - x_b), x_f = alpha(2x_a + x_b), x_g = alpha(x_a + 2x_b), '
                 '(2/3)(x_a^2 + x_a x_b + x_b^2) = x_d^2, alpha^2 = 1/3',
    'on_H': True,
    'plane_image': '4(S^2 + S D + D^2) = 3 m^2' if img_plus == 0 else ('4(S^2 - S D + D^2) = 3 m^2' if img_minus == 0 else None),
    'image_param': [str(mm), str(SS), str(DD)],
}
assert img_plus == 0
# all nine entries along the conic
ent = {c: sp.expand(lform(c, (mm, SS, DD))) for c in CELLS}
out['MR_conic']['entries'] = {str(c): str(ent[c]) for c in CELLS}
# the example a = 7 + sqrt3, b = 7 - sqrt3 (d = 10)
r3 = sp.sqrt(3)
ex = {a: 7 + r3, b: 7 - r3}
exvals = {c: sp.nsimplify(sp.expand(ent[c].subs(ex))) for c in CELLS}
sums = set()
for line in ([(1, 0), (-1, -1), (0, 1)], [(-1, 1), (0, 0), (1, -1)], [(0, -1), (1, 1), (-1, 0)],
             [(1, 0), (-1, 1), (0, -1)], [(-1, -1), (0, 0), (1, 1)], [(0, 1), (1, -1), (-1, 0)],
             [(1, 0), (0, 0), (-1, 0)], [(0, 1), (0, 0), (0, -1)]):
    sums.add(sp.expand(sum(exvals[c] for c in line)))
assert len(sums) == 1
out['MR_conic']['example_a=7+sqrt3_b=7-sqrt3'] = {str(c): str(exvals[c]) for c in CELLS}
out['MR_conic']['example_magic_sum'] = str(sums.pop())
out['MR_conic']['example_distinct'] = len(set(exvals.values())) == 9

# ---------------------------------------------------------------- 2. all 32 conics over Gamma
# Gamma: 4(S^2+SD+D^2) = 3 m^2, rational point (m:S:D) = (2:1:1); parametrise by lines through it.
P0 = (2, 1, 1)
# line through P0 with direction (0, t, u) in the (S, D) plane: (m, S, D) = (2 w, w + k t, w + k u)
w, k = sp.symbols('w k')
G = lambda M_, S_, D_: 4 * (S_**2 + S_ * D_ + D_**2) - 3 * M_**2
ex2 = sp.expand(G(2 * w, w + k * t, w + k * u))
# ex2 = k*(lin(w) + k*quad) -> second intersection
coef_k1 = sp.Poly(ex2, k).coeff_monomial(k)
coef_k2 = sp.Poly(ex2, k).coeff_monomial(k**2)
# k = -coef_k1/coef_k2 * ... ; take w = coef_k2, k = -coef_k1/w*w = -coef_k1 (homogeneous rescaling)
wv = coef_k2
kv = sp.expand(-coef_k1 / w)
par = [sp.expand(2 * wv), sp.expand(wv + kv * t), sp.expand(wv + kv * u)]
g0 = sp.gcd(sp.gcd(par[0], par[1]), par[2])
par = [sp.factor(sp.cancel(x / g0)) for x in par]
par = [sp.expand(x) for x in par]
assert sp.expand(G(*par)) == 0
out['Gamma_param'] = [str(x) for x in par]
# restrictions of all nine forms to Gamma
restr = {}
for c in CELLS:
    f = sp.factor_list(sp.expand(lform(c, par)), t, u)
    restr[c] = f
tang = {}
for c in CELLS:
    const, facs = restr[c]
    if len(facs) == 1 and facs[0][1] == 2:
        tang[c] = (const, facs[0][0])
out['Gamma_tangent_cells'] = sorted([list(c) for c in tang])
kap = {c: sqfree_class(tang[c][0]) for c in tang}
out['Gamma_kappa'] = {str(c): kap[c] for c in tang}
# the conics on H: x_c = eps_c sqrt(const_c) * w_c for c in A' = A_H \ {d}, x_d^2 = m|Gamma
Aprime = [c for c in A_H if c != (0, 0)]
assert all(c in tang for c in Aprime)
ratios = [sp.Rational(tang[c][0]) / sp.Rational(tang[Aprime[0]][0]) for c in Aprime]
out['conic_field_generators'] = F2_span_classes(ratios)
# The transversal cell (0,0) on Gamma: m|Gamma
out['m_on_Gamma'] = str(sp.factor(par[0]))
# explicit sample conic and count of sign classes
conics = []
for eps in itertools.product((1, -1), repeat=len(Aprime) - 1):
    signs = (1,) + eps
    conics.append(signs)
out['number_of_conics'] = len(conics)
# verify one conic lies on H symbolically: x_c = sqrt(const_c) w_c, x_d^2 = m
z = sp.symbols('z')
xs2 = {c: sp.sqrt(sp.Rational(tang[c][0])) * tang[c][1] for c in Aprime}
for lam in relations(A_H):
    e = sum(lam[c] * (xs2[c] ** 2 if c != (0, 0) else par[0]) for c in lam)
    assert sp.expand(e) == 0
out['conics_verified_on_H'] = True
# linear relations among the x_c on the span of the conic (span = plane in P^6, x_d free)
W = sp.Matrix([[sp.Poly(sp.expand(xs2[c]), t, u).coeff_monomial(mon) for mon in (t, u)] for c in Aprime])
out['conic_span_rank_without_d'] = W.rank()

# ---------------------------------------------------------------- 3. the degree-4 curves (eq. (17))
# MR: x_a = i alpha x_g, x_d = -alpha x_g, x_e = i x_f, x_b^2 + x_f^2 = (2/3) x_g^2, x_c^2 - x_f^2 = (2/3) x_g^2
I = sp.I
bb, cc, ff, gg = sp.symbols('bb cc ff gg')
xs3 = {LET['a']: I * al * gg, LET['b']: bb, LET['c']: cc, LET['d']: -al * gg, LET['e']: I * ff,
       LET['f']: ff, LET['g']: gg}
for lam in relations(A_H):
    e = sp.expand(sum(lam[c] * xs3[c] ** 2 for c in lam))
    e = sp.expand(e.subs(al**2, sp.Rational(1, 3)))
    e = sp.expand(e.subs(bb**2, sp.Rational(2, 3) * gg**2 - ff**2))
    e = sp.expand(e.subs(cc**2, sp.Rational(2, 3) * gg**2 + ff**2))
    assert e == 0, e
# plane image: m = x_d^2 = g^2/3, S = x_a^2 - m = -g^2/3 - g^2/3, so S = -2m: the line 2m + S = 0
mq = gg**2 / 3
Sq = sp.expand(-gg**2 / 3 - mq)
out['MR_quartic'] = {
    'equations': 'x_a = i alpha x_g, x_d = -alpha x_g, x_e = i x_f, x_b^2 + x_f^2 = (2/3)x_g^2, '
                 'x_c^2 - x_f^2 = (2/3)x_g^2, alpha^2 = 1/3',
    'on_H': True,
    'plane_image': 'the line 2m + S = 0' if sp.expand(2 * mq + Sq) == 0 else None,
}
# Forms restricted to the line S = -2m (param (m, D))
lineforms = {c: sp.expand(lform(c, (m, -2 * m, D))) for c in CELLS}
out['MR_quartic']['forms_on_line'] = {str(c): str(lineforms[c]) for c in A_H}
# zeros on the line: group cells of A_H by zero point
zeros = {}
for c in A_H:
    f = lineforms[c]
    pt = sp.solve(f.subs(m, 1), D) if f.subs(m, 1).has(D) else ['m=0']
    zeros.setdefault(str(pt), []).append(c)
out['MR_quartic']['zero_classes_on_line'] = list(zeros.values())
N = len(zeros)
r = N - 1
out['MR_quartic']['N'] = N
out['MR_quartic']['r'] = r
out['MR_quartic']['genus'] = 1 + 2**(r - 2) * (N - 4)
out['MR_quartic']['degree_in_P6'] = 2**(r - 1)
out['MR_quartic']['components'] = 2**(6 - r)
# relation constants (ratios of proportional restrictions)
kap2 = []
for cls in zeros.values():
    for c in cls[1:]:
        q = sp.cancel(lineforms[c] / lineforms[cls[0]])
        kap2.append(q)
out['MR_quartic']['ratios'] = [str(q) for q in kap2]
out['MR_quartic']['field_generators'] = F2_span_classes(kap2)

# ---------------------------------------------------------------- 4. Jacobian and ranks
# abstract curve over Q in the coordinates (x_b, x_c, x_d, x_e): x_b^2 = 3m - D, x_c^2 = m + D, x_e^2 = m - D,
# m = x_d^2; i.e. E0: x_b^2 - x_e^2 = 2 x_d^2, x_c^2 + x_e^2 = 2 x_d^2.
# parametrise x_c^2 + x_e^2 = 2 x_d^2 by (c, e, d) = (1 - 2t - t^2, 1 + 2t - t^2, 1 + t^2)
cpar, epar, dpar = 1 - 2 * t - t**2, 1 + 2 * t - t**2, 1 + t**2
assert sp.expand(cpar**2 + epar**2 - 2 * dpar**2) == 0
quart = sp.expand(2 * dpar**2 + epar**2)  # = x_b^2
out['E0_quartic_model'] = 'y^2 = ' + str(quart)
pq = pari(str(quart).replace('**', '^'))
E = pari.ellinit(pari.ellfromeqn(pari('y^2') - pq))
Emin = pari.ellminimalmodel(E)
out['Jacobian_E0'] = {'a-invariants': [str(x) for x in Emin[:5]], 'conductor': str(pari.ellglobalred(Emin)[0]),
                      'j': str(Emin[12])}
ranks = {}
for dtw in (1, -1, 3, -3):
    c4, c6 = Emin[9], Emin[10]
    Et = pari.ellinit([0, 0, 0, -27 * c4 * dtw**2, -54 * c6 * dtw**3])
    Et = pari.ellminimalmodel(Et)
    rk = pari.ellrank(Et)
    ranks[str(dtw)] = {'a-invariants': [str(x) for x in Et[:5]], 'rank_bounds': [int(rk[0]), int(rk[1])],
                       'torsion': str(pari.elltors(Et)[0])}
out['Jacobian_E0']['twists'] = ranks
lo = sum(v['rank_bounds'][0] for v in ranks.values())
hi = sum(v['rank_bounds'][1] for v in ranks.values())
out['Jacobian_E0']['rank_over_Q(i,sqrt3)_bounds'] = [lo, hi]
# Q-points of the quartic model (search) and local solubility of E0 itself
pts = pari.hyperellratpoints(pq, 200)
out['E0_quartic_rational_points_ht200'] = [str(p) for p in pts][:10]

with open(os.path.join(HERE, 'mr_hourglass.json'), 'w') as fh:
    json.dump(out, fh, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
