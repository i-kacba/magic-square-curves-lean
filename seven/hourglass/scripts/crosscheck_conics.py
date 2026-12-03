"""Cross-check of the six genus-one conics over Q(sqrt 3) on 7f with search/low-degree/census.json (hourglass track).

Reads the census records for the hourglass configuration whose conic is defined over Q(sqrt 3), rebuilds each
quadratic form from `conic_matrix_exact` (entry [a, b] = a + b sqrt 3, X = (m, S, D)), and decides, exactly, whether
it equals one of the six conics C_A+-, C_B+-, C_C+- of seven/hourglass/REPORT.md up to a scalar.  Also recomputes
the odd places of the seven cells on C_A+ and C_B+ (B = 4, genus-one lifts).
Run:  REPO/.venv/bin/python seven/hourglass/scripts/crosscheck_conics.py
"""
import json
from sympy import symbols, sqrt, expand, Rational, Poly, simplify, Matrix, factor_list, solve, I as Im

m, S, D, t = symbols('m S D t')
r3 = sqrt(3)
mine = {}
for sgn, tag in ((1, '+'), (-1, '-')):
    mine['C_A' + tag] = m**2 - S*D - sgn*r3/2*m*(S - D)
    mine['C_B' + tag] = m**2 + S**2 + S*D - sgn*(r3*m*S + r3/2*m*D)
    mine['C_C' + tag] = m**2 + D**2 + S*D - sgn*(r3*m*D + r3/2*m*S)

def same_up_to_scalar(F, G):
    pf = Poly(expand(F), m, S, D); pg = Poly(expand(G), m, S, D)
    if set(pf.monoms()) != set(pg.monoms()): return False
    mons = pf.monoms(); c0 = simplify(pg.coeff_monomial(mons[0]) / pf.coeff_monomial(mons[0]))
    return all(simplify(pg.coeff_monomial(x) - c0 * pf.coeff_monomial(x)) == 0 for x in mons)

census = json.load(open('search/low-degree/census.json'))['records']
X = Matrix([m, S, D])
print("census records for 7f (free cells (1,-1),(-1,1) or (1,1),(-1,-1)) over Q(sqrt 3):")
for r in census:
    fc = set(tuple(x) for x in r['free_cells'])
    if r['k'] == 7 and fc in ({(-1, -1), (1, 1)}, {(1, -1), (-1, 1)}) and r['curve_field'] == 'Q(sqrt 3)':
        e = r['conic_matrix_exact']
        M = Matrix(3, 3, [Rational(a) + Rational(b) * r3 for a, b in e])
        F = expand((X.T * M * X)[0])
        hits = [k for k, G in mine.items() if same_up_to_scalar(F, G)]
        print("   free", sorted(fc), " form", F, " genus", r['genus'], " B", r['B'], " equals:", hits)

cells = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1) if (i, j) not in [(1, -1), (-1, 1)]]
for name in ('C_A+', 'C_B+'):
    F = mine[name]
    # rational point (0 : 0 : 1)? check, else (0 : 1 : 0)
    for P0 in ((0, 0, 1), (0, 1, 0)):
        if simplify(F.subs({m: P0[0], S: P0[1], D: P0[2]})) == 0: break
    lam = symbols('lam')
    V = (t, 1, 0) if P0 == (0, 0, 1) else (t, 0, 1)
    G = Poly(expand(F.subs({m: P0[0] + lam*V[0], S: P0[1] + lam*V[1], D: P0[2] + lam*V[2]})), lam)
    a, b = G.all_coeffs()[0], G.all_coeffs()[1]
    pt = [expand(P0[k]*a - b*V[k]) for k in range(3)]   # second intersection, scaled by a
    assert simplify(F.subs({m: pt[0], S: pt[1], D: pt[2]})) == 0
    odd = {}
    for (i, j) in cells:
        for fac, ex in factor_list(expand(pt[0] + i*pt[1] + j*pt[2]), extension=r3)[1]:
            if ex % 2: odd.setdefault(str(fac), []).append((i, j))
    print(name, "base point", P0, ": odd places", len(odd), odd)
