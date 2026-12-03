"""Referee checks of the quotient models, fibre configurations, split curves and accounting.

Run from the repository root:

    .venv/bin/python -B -I reviews/nine-picard/check_geometry.py

Exact arithmetic only (SymPy, Fractions). Written independently of nine/picard/*.py.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
m, S, D, s, z, v, u, w, x, X = sp.symbols('m S D s z v u w x X')
CELLS = [(i, j) for i, j in product((-1, 0, 1), repeat=2)]


def form(c, mm=m, SS=S, DD=D):
    return mm + c[0] * SS + c[1] * DD


def octic(released, mm=m, SS=S, DD=D):
    return sp.prod([form(c, mm, SS, DD) for c in CELLS if c != released])


# ---------------------------------------------------------------- 1. quotient identities
def check_quotients():
    data = {'8a': ((1, 0), 1, 1 - s, lambda: {S: s, D: z}),
            '8b': ((1, 1), 2, 1 - s, lambda: {S: (s + z) / 2, D: (s - z) / 2}),
            '8c': ((0, 0), 1, 1 - s**2, lambda: {S: s, D: z})}
    for name, (released, a, H, subs) in data.items():
        f = sp.expand(octic(released).subs(m, 1).subs(subs()))
        A, C = (a + s)**2, (a - s)**2
        target = H * (1 - z**2) * (A - z**2) * (C - z**2)
        ratio = sp.cancel(f / target)
        assert ratio.is_number, (name, ratio)
        # E+ : w fixed, v = z^2, x = -H v, y = -H w  =>  y^2 = (x+H)(x+HA)(x+HC)
        W2 = target.subs(z**2, v)
        Eplus = sp.expand((X + H) * (X + H * A) * (X + H * C))
        assert sp.simplify(Eplus.subs(X, -H * v) - H**2 * W2) == 0
        # E- : u0 = z w, u0^2 = v W2; x0 = AC/v, y0 = AC u0/v^2, x = H x0, y = H y0
        Eminus = sp.expand((X - H * A * C) * (X - H * A) * (X - H * C))
        y0sq = (A * C)**2 * v * W2 / v**4
        lhs = H**2 * y0sq
        rhs = Eminus.subs(X, H * A * C / v)
        assert sp.simplify(lhs - rhs) == 0
        print(name, 'octic / model constant', ratio, ': E+ and E- identities verified')
    # 8c: (-,-) quotient, u = S^2, v = D^2, w0 = S D w
    f = sp.expand(octic((0, 0)).subs(m, 1))
    g = sp.expand(u * v * (1 - u) * (1 - v) * (v**2 - 2 * (1 + u) * v + (1 - u)**2))
    assert sp.expand(S**2 * D**2 * f - g.subs({u: S**2, v: D**2})) == 0
    d, R = u * (1 - u), (1 - u)**2
    E0 = (X - d * R) * (X**2 - 2 * d * (1 + u) * X + d * d * R)
    w0sq = g
    assert sp.simplify((d * R)**2 * w0sq / v**4 - E0.subs(X, d * R / v)) == 0
    print('8c E0 identity verified')


# ---------------------------------------------------------------- 2. fibre configurations
def models():
    out = {}
    for name, a, H in (('8a', 1, 1 - s), ('8b', 2, 1 - s), ('8c', 1, 1 - s**2)):
        A, C = (a + s)**2, (a - s)**2
        out[name + '+'] = ((X + H) * (X + H * A) * (X + H * C), 2)
        if name != '8c':
            out[name + '-'] = ((X - H * A * C) * (X - H * A) * (X - H * C), 3)
    d, R = s * (1 - s), (1 - s)**2
    out['8c0'] = ((X - d * R) * (X**2 - 2 * d * (1 + s) * X + d * d * R), 2)
    return out


def invariants(cubic):
    P = sp.Poly(sp.expand(cubic), X)
    _, a2, a4, a6 = [sp.expand(c) for c in P.all_coeffs()]
    b2, b4, b6 = 4 * a2, 2 * a4, 4 * a6
    b8 = sp.expand(b2 * a6 - a4**2)
    c4 = sp.expand(b2**2 - 24 * b4)
    c6 = sp.expand(-b2**3 + 36 * b2 * b4 - 216 * b6)
    Delta = sp.expand(-b2**2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6)
    return (a2, a4, a6), c4, c6, Delta


def kodaira(vD, v4, v6):
    if vD == 0:
        return None, 0, 0
    if v4 == 0:
        return f'I{vD}', vD, vD - 1
    table = {2: ('II', 2, 0), 3: ('III', 3, 1), 4: ('IV', 4, 2), 8: ('IV*', 8, 6), 9: ('III*', 9, 7),
             10: ('II*', 10, 8)}
    if vD == 6 and v4 >= 2 and v6 >= 3:
        return 'I0*', 6, 4
    if vD > 6 and v4 == 2 and v6 == 3:
        n = vD - 6
        return f'I{n}*', vD, n + 4
    return table[vD]


def val(poly, root, var=s, modulus=None):
    P = sp.Poly(poly, var, modulus=modulus) if modulus else sp.Poly(poly, var)
    if P.is_zero:
        return 99
    k = 0
    lin = sp.Poly(var - root, var, modulus=modulus) if modulus else sp.Poly(var - root, var)
    while True:
        q, r = sp.div(P, lin)
        if not r.is_zero:
            return k
        P, k = q, k + 1


def configuration(cubic, chi, modulus=None):
    (a2, a4, a6), c4, c6, Delta = invariants(cubic)
    for k, a in ((2, a2), (4, a4), (6, a6)):
        assert sp.degree(a, s) <= k * chi
    PD = sp.Poly(Delta, s, modulus=modulus) if modulus else sp.Poly(Delta, s)
    fac = PD.factor_list()[1]
    fibres = []
    for f, e in fac:
        if f.degree() == 1:
            root = -f.all_coeffs()[1] * (sp.invert(f.all_coeffs()[0], modulus) if modulus else 1 / f.all_coeffs()[0])
            if modulus:
                root = root % modulus
            t = kodaira(val(Delta, root, modulus=modulus), val(c4, root, modulus=modulus),
                        val(c6, root, modulus=modulus))
            minimal = not (val(c4, root, modulus=modulus) >= 4 and val(c6, root, modulus=modulus) >= 6
                           and val(Delta, root, modulus=modulus) >= 12)
            assert minimal
            fibres.append((sp.Integer(root), t))
        else:
            # irreducible factor of higher degree: e simple roots each with v(Delta)=e, v(c4)=? (check)
            g = sp.Poly(c4, s, modulus=modulus) if modulus else sp.Poly(c4, s)
            assert sp.gcd(g, f).degree() == 0, 'additive fibre on a non-rational place'
            fibres.append((f'deg{f.degree()} factor', (f'I{e}', e, e - 1), f.degree()))
    # infinity
    t_ = sp.Symbol('t_')
    def at_inf(poly, weight):
        P = sp.Poly(poly, s)
        dgr = P.degree() if not P.is_zero else -10**6
        if modulus:
            Pm = sp.Poly(poly, s, modulus=modulus)
            dgr = Pm.degree() if not Pm.is_zero else -10**6
        return weight - dgr
    vD, v4, v6 = at_inf(Delta, 12 * chi), at_inf(c4, 4 * chi), at_inf(c6, 6 * chi)
    assert not (v4 >= 4 and v6 >= 6 and vD >= 12)
    fibres.append(('inf', kodaira(vD, min(v4, 99), min(v6, 99))))
    euler = 0
    triv = 2
    for fb in fibres:
        if len(fb) == 3:
            euler += fb[1][1] * fb[2]
            triv += fb[1][2] * fb[2]
        else:
            if fb[1][0] is not None:
                euler += fb[1][1]
                triv += fb[1][2]
    assert euler == 12 * chi, (euler, chi)
    return fibres, triv


def check_fibres():
    expected_triv = {'8a+': 18, '8a-': 29, '8b+': 18, '8b-': 28, '8c+': 17, '8c0': 20}
    primes = {'8a+': [11, 7, 13, 5], '8a-': [7, 11, 13, 5], '8b+': [19, 7, 11, 13, 5], '8b-': [11, 7, 13, 5],
              '8c+': [7, 11, 13, 5], '8c0': [7, 11, 5]}
    bad = {('8b-', 5)}  # I2 at -3 and I4 at 2 merge mod 5; p = 5 is not used for this model
    for name, (cubic, chi) in models().items():
        fibres, triv = configuration(cubic, chi)
        assert triv == expected_triv[name], (name, triv)
        print(name, 'chi', chi, 'trivial lattice', triv, 'fibres',
              [(str(f[0]), f[1][0]) for f in fibres if f[1][0]])
        for p in primes[name]:
            fp, tp = configuration(cubic, chi, modulus=p)
            same = sorted(str(f[1][0]) for f in fp if f[1][0]) == sorted(str(f[1][0]) for f in fibres if f[1][0])
            print('   mod', p, 'fibre types', 'identical' if same else 'DIFFERENT', 'trivial', tp)
            assert (same and tp == triv) == ((name, p) not in bad)


# ---------------------------------------------------------------- 3. K3 identification of E+
def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def det3(a, b, c):
    return sum(a[i] * cross(b, c)[i] for i in range(3))


def matrix_from_frame(src, dst):
    """3x3 matrix M (rational) with row-covector images: src[k] M ~ dst[k] for 4 covectors."""
    Ms = sp.Matrix(src[:3])
    Md = sp.Matrix(dst[:3])
    lam_s = sp.Matrix([src[3]]) * Ms.inv()
    lam_d = sp.Matrix([dst[3]]) * Md.inv()
    if 0 in list(lam_s) or 0 in list(lam_d):
        return None
    As = sp.diag(*lam_s) * Ms
    Ad = sp.diag(*lam_d) * Md
    return As.inv() * Ad


def equivalent(lines, target):
    lines = [tuple(map(sp.Integer, l)) for l in lines]
    target = [tuple(map(sp.Integer, l)) for l in target]
    frame = None
    for quad in combinations(range(6), 4):
        if all(det3(*[lines[i] for i in tri]) != 0 for tri in combinations(quad, 3)):
            frame = quad
            break
    rest = [i for i in range(6) if i not in frame]
    for image in permutations(range(6), 4):
        dst = [target[i] for i in image]
        if any(det3(*tri) == 0 for tri in combinations(dst, 3)):
            continue
        M = matrix_from_frame([lines[i] for i in frame], dst)
        if M is None:
            continue
        ok = True
        for i in rest:
            img = sp.Matrix([lines[i]]) * M
            if not any(sp.Matrix([img, sp.Matrix([t])]).rank() == 1 for k, t in enumerate(target) if k not in image):
                ok = False
                break
        if ok:
            return M
    return None


def six_types():
    configs = json.loads((ROOT / 'surfaces/invariants/configurations.json').read_text())['configurations']
    reps = {c['name']: frozenset(map(tuple, c['cells'])) for c in configs if c['k'] == 6}
    group = []
    for perm in ((0, 1), (1, 0)):
        for sg in product((1, -1), repeat=2):
            group.append(lambda c, perm=perm, sg=sg: (sg[0] * c[perm[0]], sg[1] * c[perm[1]]))
    orbit_of = {}
    for name, rep in reps.items():
        for g in group:
            orbit_of[frozenset(g(c) for c in rep)] = name
    assert len(orbit_of) == 84 and len(set(orbit_of.values())) == 16
    return orbit_of


def check_k3_identification(orbit_of):
    # coordinates (s : x : t) after v = 1 + s x; branch lines of the E+ double planes
    cases = {
        '8a E+': [(1, 0, 0), (-1, 0, 1), (0, 1, 0), (1, -1, 2), (1, -1, -2), (0, 0, 1)],
        '8c E+': [(1, 0, 0), (-1, 0, 1), (1, 0, 1), (0, 1, 0), (1, -1, 2), (1, -1, -2)],
    }
    # check the substitution on the affine equation
    for name, a, H in (('8a', 1, 1 - s), ('8c', 1, 1 - s**2)):
        A, C = (a + s)**2, (a - s)**2
        W2 = H * (1 - v) * (A - v) * (C - v)
        lhs = sp.factor(W2.subs(v, 1 + s * x))
        rhs = -s**3 * H * x * (s + 2 - x) * (s - 2 - x)
        assert sp.expand(lhs - rhs) == 0
    ranks = {'6a': 20, '6b': 19, '6c': 20, '6d': 20, '6e': 18, '6f': 19, '6g': 18, '6h': 19, '6i': 19,
             '6j': 19, '6k': 20, '6l': 19, '6m': 19, '6n': 18, '6o': 20, '6p': 20}
    def triples(ls):
        return sum(det3(*tri) == 0 for tri in combinations(ls, 3))

    for name, lines in cases.items():
        found = []
        for subset, type_name in orbit_of.items():
            target = [(1, i, j) for i, j in sorted(subset)]
            if triples(target) != triples(lines):
                continue
            if equivalent(lines, target) is not None:
                found.append(type_name)
        print(name, 'projectively equivalent (over Q) to six-line types', sorted(set(found)),
              '-> refereed rho', {t: ranks[t] for t in set(found)})


# ---------------------------------------------------------------- 4. split curves on 8c
def check_split_curves():
    f = octic((0, 0))
    tt = sp.Symbol('tt')
    curves = {
        'line m=0': {m: 0, S: 1, D: tt},
        # m^2 = S^2 + D^2 via (m:S:D) = (1+t^2 : 1-t^2 : 2t)
        'circle m^2=S^2+D^2': {m: 1 + tt**2, S: 1 - tt**2, D: 2 * tt},
        # m^2 = S^2 - 3 D^2 via rational point (1:1:0): (m:S:D) = (3t^2+1 : 3t^2-1... ) found below
    }
    # parametrise S^2 - 3D^2 = m^2 through (1:1:0): line S = m + k D
    k = tt
    # (m + kD)^2 - 3D^2 = m^2 -> 2 m k D + (k^2-3) D^2 = 0 -> D = -2mk/(k^2-3); take m = k^2-3
    curves['conic m^2=S^2-3D^2'] = {m: k**2 - 3, S: (k**2 - 3) - 2 * k**2, D: -2 * k}
    curves['conic m^2=D^2-3S^2'] = {m: k**2 - 3, D: (k**2 - 3) - 2 * k**2, S: -2 * k}
    for name, sub in curves.items():
        if name.startswith('conic m^2=S^2-3'):
            assert sp.expand((sub[S]**2 - 3 * sub[D]**2 - sub[m]**2)) == 0
        if name.startswith('conic m^2=D^2-3'):
            assert sp.expand((sub[D]**2 - 3 * sub[S]**2 - sub[m]**2)) == 0
        if name.startswith('circle'):
            assert sp.expand(sub[S]**2 + sub[D]**2 - sub[m]**2) == 0
        g = sp.factor(sp.expand(f.subs(sub, simultaneous=True)))
        c, facs = sp.factor_list(g)
        odd = [(b, e) for b, e in facs if e % 2]
        sq = sp.Integer(c)
        assert not odd, (name, g)
        num, den = sp.fraction(sq)
        cls = sp.sqrt(abs(num * den)).simplify()
        print(name, ': restriction =', c, '* square;  sheets defined over Q(sqrt(', sp.factorint(num * den), 'sign', sp.sign(c), '))')
    # characters under the Klein group (sigma_S: S->-S, sigma_D: D->-D, w fixed)
    sheets = {'line m=0': S * D * (S**2 - D**2), 'circle': S**2 * D**2,
              'conic S^2-3D^2': (S**2 - m**2) * (S**2 - 4 * m**2)}
    for name, sheet in sheets.items():
        sigS = sp.simplify(sheet.subs(S, -S) / sheet)
        sigD = sp.simplify(sheet.subs(D, -D) / sheet)
        print('   sheet', name, 'w =', sheet, '; (sigma_S, sigma_D) act on the sheet difference by', (sigS, sigD))
    # check the third sheet formula: on S^2 - 3D^2 = m^2 the octic equals (4/27)((S^2-m^2)(S^2-4m^2))^2
    sub = curves['conic m^2=S^2-3D^2']
    lhs = sp.expand(f.subs(sub, simultaneous=True))
    rhs = sp.expand(sp.Rational(4, 27) * (((sub[S]**2 - sub[m]**2) * (sub[S]**2 - 4 * sub[m]**2))**2))
    assert lhs == rhs
    print('   on S^2-3D^2=m^2: octic = (4/27) ((S^2-m^2)(S^2-4m^2))^2, sheets over Q(sqrt 3): character chi_12')
    # plane intersections of the three curves and the octic's multiple points they pass through
    pts = {'circle': S**2 + D**2 - m**2, 'conicA': S**2 - 3 * D**2 - m**2, 'conicB': D**2 - 3 * S**2 - m**2,
           'line': m}
    for (n1, f1), (n2, f2) in combinations(pts.items(), 2):
        sol = sp.solve([f1.subs(m, 1), f2.subs(m, 1)], [S, D], dict=True) if n1 != 'line' and n2 != 'line' \
            else sp.solve([f2.subs(m, 0).subs(S, 1)] if n1 == 'line' else [f1.subs(m, 0).subs(S, 1)], [D], dict=True)
        print('   intersection', n1, n2, sol)


# ---------------------------------------------------------------- 5. accounting
def check_accounting(orbit_of):
    ranks = {'6a': 20, '6b': 19, '6c': 20, '6d': 20, '6e': 18, '6f': 19, '6g': 18, '6h': 19, '6i': 19,
             '6j': 19, '6k': 20, '6l': 19, '6m': 19, '6n': 18, '6o': 20, '6p': 20}
    T8 = {'8a': 9, '8b': 10, '8c': 8}
    eight = {'8a': (1, 0), '8b': (1, 1), '8c': (0, 0)}
    for name, released in eight.items():
        cells = [c for c in CELLS if c != released]
        types = Counter(orbit_of[frozenset(sub)] for sub in combinations(cells, 6))
        six = sum(n * (22 - ranks[t]) for t, n in types.items())
        rho = 254 - six - T8[name]
        print(name, 'six-subset types', dict(sorted(types.items())), 'six-line sum', six, 'rho', rho)
    types = Counter(orbit_of[frozenset(sub)] for sub in combinations(CELLS, 6))
    six = sum(n * (22 - ranks[t]) for t, n in types.items())
    kinds = Counter()
    for c in CELLS:
        kinds['8c' if c == (0, 0) else ('8b' if 0 not in c else '8a')] += 1
    eight_sum = sum(kinds[k] * T8[k] for k in kinds)
    print('9a six-line sum', six, 'eight-subset kinds', dict(kinds), 'eight-line sum', eight_sum,
          'rho', 766 - six - eight_sum)


if __name__ == '__main__':
    check_quotients()
    check_fibres()
    orbit_of = six_types()
    check_k3_identification(orbit_of)
    check_split_curves()
    check_accounting(orbit_of)
