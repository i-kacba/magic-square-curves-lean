"""Core routines of the low-degree search (Stage III, track search-lowdeg).

Setting.  A 3x3 magic square is m + i*S + j*D for (i, j) in {-1,0,1}^2, laid out as

    m+S     m-S-D   m+D          (1,0)   (-1,-1)  (0,1)
    m-S+D   m       m+S-D   =    (-1,1)  (0,0)    (1,-1)
    m-D     m+S+D   m-S          (0,-1)  (1,1)    (-1,0)

A plane curve C in P^2 = {(m:S:D)} is given by a parametrisation by binary forms
(m(t,u), S(t,u), D(t,u)) (proper, i.e. birational onto C, so that C~ = P^1).
For a cell set A, `analyze` computes the data of the genus criterion
(REPORT.md, Theorem C1):

  r = dim of the F2-span V of the divisors mod 2 of the ratios l_c/l_c0 (c in A),
  B = number of geometric points of C~ in the support of V,
  g = 1 + 2^(r-2) (B - 4)  (r >= 1),  g = 0 (r = 0),
  N = the even relations n with sum n_c v_c = 0, kappa_n = square class of the
      constant in prod l_c^n_c = kappa_n h^2; components are defined over
      Q(sqrt(kappa_n)).

When the components are defined over Q, `tower` reduces the curve
Y : z_i^2 = l_{c_i} l_{c0}  (i = 1..r)  through conics with rational points
to P^1 (genus 0) or to a quartic y^2 = q(x) (genus 1); `genus_one_data`
searches points and computes the Jacobian and its rank with PARI.

Everything is exact (sympy over QQ, PARI over Q).  Floating point is not used.
"""
from fractions import Fraction
from functools import reduce
import itertools

import sympy as sp
import cypari2

pari = cypari2.Pari()
pari.allocatemem(400 * 10**6, silent=True)

t, u, s, v = sp.symbols('t u s v')

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
BOARD = [[(1, 0), (-1, -1), (0, 1)],
         [(-1, 1), (0, 0), (1, -1)],
         [(0, -1), (1, 1), (-1, 0)]]
POS = {cell: (r, c) for r, row in enumerate(BOARD) for c, cell in enumerate(row)}

# The 8 symmetries of the board act on (i, j) as the signed permutation matrices.
SYMS = []
for perm in ((0, 1), (1, 0)):
    for sg in itertools.product((1, -1), repeat=2):
        SYMS.append((perm, sg))


def act(g, cell):
    perm, sg = g
    return (sg[0] * cell[perm[0]], sg[1] * cell[perm[1]])


def act_set(g, A):
    return tuple(sorted(act(g, c) for c in A))


def canon(A):
    return min(act_set(g, A) for g in SYMS)


def orbit_reps(k):
    reps = sorted({canon(A) for A in itertools.combinations(CELLS, k)})
    return reps


def mask(A):
    """Board picture of a cell set: X = square required, . = free; rows separated by /."""
    A = set(A)
    return '/'.join(''.join('X' if cell in A else '.' for cell in row) for row in BOARD)


def cellname(c):
    return '(%d,%d)' % c


def complement(A):
    return tuple(c for c in CELLS if c not in set(A))


# Grid lines (collinear triples of the dual grid) and the crossing points.
GRID_LINES = []
for a in (-1, 0, 1):
    GRID_LINES.append(tuple((a, j) for j in (-1, 0, 1)))
    GRID_LINES.append(tuple((i, a) for i in (-1, 0, 1)))
GRID_LINES.append(tuple((k, k) for k in (-1, 0, 1)))
GRID_LINES.append(tuple((k, -k) for k in (-1, 0, 1)))


def cell_form(c):
    """Coefficient vector of l_c = m + i S + j D."""
    return (1, c[0], c[1])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def normalize_proj(p):
    p = [Fraction(x) for x in p]
    den = reduce(lambda x, y: x * y // sp.gcd(x, y), [x.denominator for x in p], 1)
    q = [int(x * den) for x in p]
    g = reduce(sp.gcd, [abs(x) for x in q if x != 0])
    q = [x // g for x in q]
    for x in q:
        if x != 0:
            if x < 0:
                q = [-y for y in q]
            break
    return tuple(int(x) for x in q)


def crossing_points():
    """Points of P^2 where >= 2 cell lines meet, with the set of cells through each."""
    pts = {}
    for c1, c2 in itertools.combinations(CELLS, 2):
        p = normalize_proj(cross(cell_form(c1), cell_form(c2)))
        pts.setdefault(p, set()).update((c1, c2))
    return {p: tuple(sorted(cs)) for p, cs in pts.items()}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


# ---------------------------------------------------------------- arithmetic

def sqclass(q):
    """Squarefree representative (integer, sign kept) of the class of a nonzero rational."""
    q = Fraction(q)
    assert q != 0
    return int(pari.core(q.numerator * q.denominator))


def is_rat_square(q):
    q = Fraction(q)
    return q > 0 and sqclass(q) == 1


def isqrt_exact(n):
    r = sp.integer_nthroot(n, 2)
    return r[0] if r[1] else None


# ---------------------------------------------------------------- GF(2)

def gf2_eliminate(vecs):
    """vecs: list of int bitmasks. Returns (rank, kernel) where kernel is a list of
    combination bitmasks (bit k = vector k) spanning the relations sum = 0."""
    basis = {}  # pivot bit -> (vec, comb)
    kernel = []
    for k, vec in enumerate(vecs):
        comb = 1 << k
        while vec:
            p = vec.bit_length() - 1
            if p in basis:
                bv, bc = basis[p]
                vec ^= bv
                comb ^= bc
            else:
                basis[p] = (vec, comb)
                break
        if vec == 0:
            kernel.append(comb)
    return len(basis), kernel


def gf2_span(vecs):
    span = {0}
    for x in vecs:
        span |= {y ^ x for y in span}
    return span


# ---------------------------------------------------------------- binary forms

_FCACHE = {}


def factor_form(F, x=t, y=u):
    """Factor a binary form over Q. Returns (const, {normalised irreducible: (mult, degree)})."""
    F = sp.expand(F)
    if F == 0:
        raise ValueError('zero form')
    key0 = (F, x, y)
    if key0 in _FCACHE:
        return _FCACHE[key0]
    res = _factor_form(F, x, y)
    _FCACHE[key0] = res
    return res


def _factor_form(F, x, y):
    const, facs = sp.factor_list(F, x, y)
    out = {}
    for f, e in facs:
        P = sp.Poly(f, x, y)
        # normalise: primitive, positive leading coefficient in lex order
        lc = P.coeffs()[0]
        if lc < 0:
            P = -P
            if e % 2:
                const = -const
        key = sp.expand(P.as_expr())
        d = P.total_degree()
        if key in out:
            out[key] = (out[key][0] + e, d)
        else:
            out[key] = (e, d)
    return sp.Rational(const), out


def form_degree(F, x=t, y=u):
    return sp.Poly(sp.expand(F), x, y).total_degree()


def eval_form(F, a, b, x=t, y=u):
    return sp.Rational(sp.expand(F).subs({x: a, y: b}))


# ---------------------------------------------------------------- the criterion

def cell_values(param, x=t, y=u):
    m, S, D = param
    return {c: sp.expand(m + c[0] * S + c[1] * D) for c in CELLS}


def analyze(param, A, x=t, y=u, c0=None):
    """Genus criterion for the lift of the parametrised curve to X_A.

    param: (m, S, D) binary forms of equal degree in (x, y), proper parametrisation.
    Returns a dict with r, B, genus, number of geometric components, the square
    classes kappa of the relation constants, and the model data."""
    A = tuple(sorted(A))
    L = cell_values(param, x, y)
    zero = [c for c in A if L[c] == 0]
    res = {'cells': [list(c) for c in A], 'mask': mask(A)}
    if zero:
        res['in_cell_line'] = [list(c) for c in zero]
        return res
    places = {}
    fac = {}
    for c in A:
        const, f = factor_form(L[c], x, y)
        fac[c] = (const, f)
        for key, (e, d) in f.items():
            places.setdefault(key, d)
    keys = list(places)
    idx = {k: n for n, k in enumerate(keys)}
    vec = {}
    for c in A:
        w = 0
        for key, (e, d) in fac[c][1].items():
            if e % 2:
                w |= 1 << idx[key]
        vec[c] = w
    if c0 is None:
        c0 = A[0]
    diffs = [vec[c] ^ vec[c0] for c in A if c != c0]
    supp = 0
    for w in diffs:
        supp |= w
    B = sum(places[keys[n]] for n in range(len(keys)) if supp >> n & 1)
    r, _ = gf2_eliminate(diffs)
    # even relations: kernel of c -> (vec_c, 1)
    extra = 1 << len(keys)
    _, ker = gf2_eliminate([vec[c] | extra for c in A])
    kappas = []
    for comb in ker:
        prod_const = sp.Rational(1)
        exps = {}
        for k, c in enumerate(A):
            if comb >> k & 1:
                prod_const *= fac[c][0]
                for key, (e, d) in fac[c][1].items():
                    exps[key] = exps.get(key, 0) + e
        assert all(e % 2 == 0 for e in exps.values())
        kappas.append({'cells': [list(c) for k, c in enumerate(A) if comb >> k & 1],
                       'kappa': sqclass(prod_const)})
    genus = 0 if r == 0 else 1 + (2 ** r) * (B - 4) // 4 if r >= 2 else 1 + (B - 4) // 2
    if r == 1:
        assert (B - 4) % 2 == 0
    k = len(A)
    field = sorted({kp['kappa'] for kp in kappas} - {1})
    # field of definition: Q(sqrt(kappa) : kappa in field)
    res.update({'r': r, 'B': B, 'genus': genus, 'components': 2 ** (k - 1 - r),
                'relations': kappas,
                'field_generators': field,
                'components_over_Q': len(field) == 0,
                'branch_places': [str(keys[n]) for n in range(len(keys)) if supp >> n & 1]})
    # model: basis cells c_1..c_r with independent vec_c - vec_c0
    basis_cells = []
    bvecs = []
    for c in A:
        if c == c0:
            continue
        rk, _ = gf2_eliminate(bvecs + [vec[c] ^ vec[c0]])
        if rk > len(bvecs):
            bvecs.append(vec[c] ^ vec[c0])
            basis_cells.append(c)
    res['c0'] = list(c0)
    res['model_cells'] = [list(c) for c in basis_cells]
    res['_model_forms'] = [sp.expand(L[c] * L[c0]) for c in basis_cells]
    return res


# ---------------------------------------------------------------- conics and the tower

def _ternary_matrix_int(kappa, w, x, y):
    """Integral symmetric matrix of kappa*w(x,y) - z^2 (w a binary quadratic)."""
    P = sp.Poly(sp.expand(w), x, y)
    a = sp.Rational(P.coeff_monomial(x**2))
    b = sp.Rational(P.coeff_monomial(x * y))
    c = sp.Rational(P.coeff_monomial(y**2))
    M = sp.Matrix([[kappa * a, kappa * b / 2, 0], [kappa * b / 2, kappa * c, 0], [0, 0, -1]])
    den = sp.ilcm(*[sp.Rational(e).q for e in M])
    return (2 * den * M).applyfunc(sp.Integer)


def conic_point(M):
    """A rational zero of the ternary form with integral symmetric matrix M, or None."""
    G = pari.matrix(3, 3, [int(e) for e in M])
    sol = pari.qfsolve(G)
    if pari.type(sol) == 't_INT':
        return None
    return [sp.Rational(str(e)) for e in sol]


def conic_param(M, P, sv=(s, v)):
    """Parametrise the conic X^T M X = 0 through P by quadratic forms in sv."""
    S_, V_ = sv
    M = sp.Matrix(M)
    P = sp.Matrix(P)
    # choose two basis vectors not making P lie in their span
    for a, b in ((0, 1), (0, 2), (1, 2)):
        other = 3 - a - b
        if P[other] != 0:
            break
    Vv = sp.zeros(3, 1)
    Vv[a] = S_
    Vv[b] = V_
    QV = (Vv.T * M * Vv)[0]
    BPV = (P.T * M * Vv)[0]
    X = QV * P - 2 * BPV * Vv
    X = [sp.expand(e) for e in X]
    g = sp.gcd_list(X)
    X = [sp.expand(sp.cancel(e / g)) for e in X]
    return X


def odd_part(F, x, y):
    const, f = factor_form(F, x, y)
    w = sp.Integer(1)
    for key, (e, d) in f.items():
        if e % 2:
            w *= key
    return const, sp.expand(w), f


def tower(forms, x=t, y=u, maxsteps=8):
    """Reduce Y: z_i^2 = F_i(x,y) (binary forms of even degree, independent mod squares).

    Returns dict with 'kind' in {'P1', 'quartic', 'nopoint', 'const_obstruction', 'genus>1'}
    and the composed parametrisation (X(s,v), Y(s,v)) of the base."""
    cur = [sp.expand(F) for F in forms]
    X, Yp = x, y  # base coordinates as forms in current variables
    curvars = (x, y)
    steps = []
    level = 0
    while True:
        # drop forms that became squares; detect constant non-squares
        live = []
        for F in cur:
            const, w, f = odd_part(F, *curvars)
            if w == 1:
                if sqclass(const) != 1:
                    return {'kind': 'const_obstruction', 'steps': steps}
                continue
            live.append(F)
        cur = live
        if not cur:
            return {'kind': 'P1', 'param': (X, Yp), 'vars': curvars, 'steps': steps}
        # look for a combination with odd part of degree 2
        found = None
        quart = None
        for rr in range(1, len(cur) + 1):
            for sub in itertools.combinations(range(len(cur)), rr):
                G = sp.expand(reduce(lambda p, q: p * q, [cur[i] for i in sub]))
                const, w, f = odd_part(G, *curvars)
                dw = form_degree(w, *curvars) if w != 1 else 0
                if dw == 2:
                    found = (sub, const, w)
                    break
                if dw == 4 and len(cur) == 1:
                    quart = (const, w)
            if found:
                break
        if found is None:
            if quart is not None:
                return {'kind': 'quartic', 'kappa': quart[0], 'w': quart[1], 'vars': curvars,
                        'param': (X, Yp), 'steps': steps}
            return {'kind': 'genus>1', 'steps': steps}
        sub, const, w = found
        M = _ternary_matrix_int(const, w, *curvars)
        P = conic_point(M)
        if P is None:
            return {'kind': 'nopoint', 'steps': steps, 'conic': (str(const), str(w))}
        level += 1
        nv = sp.symbols('s%d v%d' % (level, level))
        Xp = conic_param(M, P, nv)
        sub_map = {curvars[0]: Xp[0], curvars[1]: Xp[1]}
        steps.append({'conic': '%s*(%s) = z^2' % (const, w), 'point': [str(e) for e in P]})
        X = sp.expand(X.subs(sub_map, simultaneous=True))
        Yp = sp.expand(Yp.subs(sub_map, simultaneous=True))
        newcur = []
        for k, F in enumerate(cur):
            if k == sub[0]:
                continue  # replaced: it is a square times the product of the others in sub
            newcur.append(sp.expand(F.subs(sub_map, simultaneous=True)))
        # if sub has >1 element, the element sub[0] is recoverable from the conic and the others
        cur = newcur
        curvars = nv
        if level > maxsteps:
            return {'kind': 'genus>1', 'steps': steps}


# ---------------------------------------------------------------- boards

def board_from_point(param, a, b, x=t, y=u):
    m, S, D = param
    mv = eval_form(m, a, b, x, y)
    Sv = eval_form(S, a, b, x, y)
    Dv = eval_form(D, a, b, x, y)
    return mv, Sv, Dv


def board_check(mSD, A):
    """Exact check of a board (m, S, D) rational. Returns dict with integer board
    scaled so that the cells in A are integer squares (if they are squares up to a
    common factor), and flags."""
    m, S, D = [Fraction(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in mSD]
    vals = {c: m + c[0] * S + c[1] * D for c in CELLS}
    nonzero = all(vals[c] != 0 for c in CELLS)
    distinct = len(set(vals.values())) == 9
    out = {'mSD': [str(m), str(S), str(D)], 'nonzero': nonzero, 'distinct': distinct}
    Az = [c for c in A if vals[c] == 0]
    Anz = [c for c in A if vals[c] != 0]
    if not Anz:
        out['squares_ok'] = False
        return out
    lam = sqclass(vals[Anz[0]])
    ok = all(sqclass(vals[c]) == lam for c in Anz)
    out['squares_ok'] = ok
    if ok:
        scaled = {c: vals[c] / lam for c in CELLS}
        den = 1
        for c in CELLS:
            den = den * scaled[c].denominator // sp.gcd(den, scaled[c].denominator)
        # make A-entries integer squares: multiply by den^2 (den^2 * q is an integer square for q a square with denominator | den^2)
        ints = {c: scaled[c] * den * den for c in CELLS}
        g = 0
        for c in CELLS:
            assert ints[c].denominator == 1
            g = sp.gcd(g, int(ints[c]))
        # remove square factors common to all
        g = int(g)
        sqf = 1
        if g:
            for p, e in sp.factorint(abs(g)).items():
                sqf *= p ** (e // 2)
        ints = {c: int(ints[c]) // (sqf * sqf) for c in CELLS}
        out['board'] = [[ints[c] for c in row] for row in BOARD]
        out['n_squares'] = sum(1 for c in CELLS if ints[c] >= 0 and isqrt_exact(ints[c]) is not None)
        out['positive'] = all(ints[c] > 0 for c in CELLS)
        out['magic_sum'] = 3 * ints[(0, 0)]
        out['is_bremner'] = is_bremner(m, S, D)
    return out


BREMNER = (Fraction(180625), Fraction(-41496), Fraction(138600))


def is_bremner(m, S, D):
    """Is (m:S:D) a board symmetry + scaling of Bremner-Sallows?"""
    if m == 0:
        return False
    a, b = sorted([abs(S / m), abs(D / m)])
    ba, bb = sorted([abs(BREMNER[1] / BREMNER[0]), abs(BREMNER[2] / BREMNER[0])])
    return (a, b) == (ba, bb)


# ---------------------------------------------------------------- genus one

def genus_one_data(kappa, w, xv, bound=200):
    """Quartic z^2 = kappa*w(x,1): points of naive height <= bound, Jacobian, rank."""
    x0, y0 = xv
    poly = sp.Poly(sp.expand(kappa * w.subs(y0, 1)), x0)
    coeffs = [int(c) if sp.Rational(c).q == 1 else None for c in poly.all_coeffs()]
    q = sp.expand(kappa * w.subs(y0, 1))
    den = sp.ilcm(*[sp.Rational(c).q for c in poly.all_coeffs()])
    # z^2 = q(x); scale z -> z/den: (den z)^2 = den^2 q
    qi = sp.expand(q * den * den)
    pq = pari(str(qi).replace('**', '^').replace(str(x0), 'x'))
    out = {'quartic': str(sp.factor(qi)), 'deg': int(sp.degree(qi, x0))}
    pts = pari.hyperellratpoints(pq, bound)
    out['points'] = [[str(p[0]), str(p[1])] for p in pts]
    lc = sp.Poly(qi, x0).LC()
    out['points_at_infinity'] = out['deg'] == 3 or (out['deg'] == 4 and is_rat_square(lc))
    E = pari.ellfromeqn(pari('y^2') - pq)
    Ei = pari.ellinit(E)
    Em = pari.ellminimalmodel(Ei)
    out['jacobian_ainvs'] = [str(a) for a in Em[:5]]
    out['conductor'] = str(pari.ellglobalred(Em)[0])
    out['j'] = str(pari.member_j(Em) if hasattr(pari, 'member_j') else Em.j())
    try:
        rk = pari.ellrank(Em)
        out['rank_bounds'] = [int(rk[0]), int(rk[1])]
    except Exception as e:  # pragma: no cover
        out['rank_bounds'] = None
        out['rank_error'] = str(e)
    out['torsion'] = int(pari.elltors(Em)[0])
    return out
