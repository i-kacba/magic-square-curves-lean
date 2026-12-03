"""Independent second implementation of the conic classification (Theorem K), in Sage.

Differences from conics_census.py: Groebner bases and varieties over QQbar (Singular via
Sage) instead of sympy gcds; all solutions, rational and algebraic, in one pass; B, r and the
genus are computed geometrically from the intersection points of the conic with the cell
lines (exact QQbar arithmetic), not from factorisations of a parametrisation; the relation
constants kappa of rational conics are evaluated at a rational point of the conic.

Run (Sage's Python):  sage-python search/low-degree/conics_sage.py
Writes search/low-degree/census_conics_sage.json and prints a comparison summary.
"""
import itertools
import json
import os
import sys

from sage.all import (QQ, QQbar, PolynomialRing, matrix, vector, Conic, Integer, gcd,
                      squarefree_part, prod, lcm)

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
GRID_LINES = []
for a in (-1, 0, 1):
    GRID_LINES.append(tuple((a, j) for j in (-1, 0, 1)))
    GRID_LINES.append(tuple((i, a) for i in (-1, 0, 1)))
GRID_LINES.append(tuple((k, k) for k in (-1, 0, 1)))
GRID_LINES.append(tuple((k, -k) for k in (-1, 0, 1)))
SYMS = [((p0, p1), (s0, s1)) for (p0, p1) in ((0, 1), (1, 0)) for s0 in (1, -1) for s1 in (1, -1)]


def form(c):
    return vector(QQ, [1, c[0], c[1]])


def crossing(c1, c2):
    return form(c1).cross_product(form(c2))


def general_position(cells):
    s = set(cells)
    return not any(set(L) <= s for L in GRID_LINES)


def concurrent(cs):
    return any(set(cs) <= set(L) for L in GRID_LINES)


def triple_point(L):
    return crossing(L[0], L[1])


def patterns():
    for T in itertools.combinations(CELLS, 5):
        if general_position(T):
            yield ('i', T, ())
    for L in GRID_LINES:
        rest = [c for c in CELLS if c not in L]
        for T in itertools.combinations(rest, 4):
            if general_position(T):
                yield ('ii', T, (triple_point(L),))
    for R in itertools.combinations(CELLS, 3):
        if concurrent(R):
            continue
        pts = [crossing(R[0], R[1]), crossing(R[1], R[2]), crossing(R[0], R[2])]
        rest = [c for c in CELLS if c not in R]
        for Pi in itertools.combinations(pts, 2):
            for T in itertools.combinations(rest, 4):
                if general_position(T):
                    yield ('iii', T, Pi)
    for L in GRID_LINES:
        P = triple_point(L)
        for l4 in CELLS:
            if l4 in L:
                continue
            for a, b in itertools.combinations(L, 2):
                Pi = (P, crossing(l4, a), crossing(l4, b))
                rest = [c for c in CELLS if c not in L and c != l4]
                for T in itertools.combinations(rest, 3):
                    if general_position(T):
                        yield ('iv322', T, Pi)
    for R in itertools.combinations(CELLS, 4):
        rest = [c for c in CELLS if c not in R]
        for order in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)):
            cyc = [R[k] for k in order]
            Pi = tuple(crossing(cyc[k], cyc[(k + 1) % 4]) for k in range(4))
            for T in itertools.combinations(rest, 3):
                if general_position(T):
                    yield ('iv2222', T, Pi)
    for L1, L2 in itertools.combinations(GRID_LINES, 2):
        common = set(L1) & set(L2)
        if len(common) != 1:
            continue
        a = [c for c in L1 if c not in common]
        b = [c for c in L2 if c not in common]
        rest = [c for c in CELLS if c not in set(L1) | set(L2)]
        for match in (((a[0], b[0]), (a[1], b[1])), ((a[0], b[1]), (a[1], b[0]))):
            Pi = (triple_point(L1), triple_point(L2), crossing(*match[0]), crossing(*match[1]))
            for T in itertools.combinations(rest, 2):
                yield ('v', T, Pi)


R6 = PolynomialRing(QQ, 'a,b,c,d,e,f,w')
a_, b_, c_, d_, e_, f_, w_ = R6.gens()
MGEN = matrix(R6, [[a_, d_, e_], [d_, b_, f_], [e_, f_, c_]])
ADJ = MGEN.adjugate()
DET = MGEN.det()
ENTRIES = [a_, b_, c_, d_, e_, f_]


def solve(T, Pi):
    """All smooth conics (primal matrices over QQbar) tangent to T, through Pi.
    Primal unknown M: point conditions linear, tangency l^T adj(M) l = 0."""
    eqs = []
    for P in Pi:
        P = vector(R6, P)
        eqs.append((P * MGEN * P))
    for c in T:
        l = vector(R6, form(c))
        eqs.append(l * ADJ * l)
    eqs.append(w_ * DET - 1)
    sols = []
    for k in range(6):  # charts: entry k = 1, earlier entries 0
        chart = [ENTRIES[n] for n in range(k)] + [ENTRIES[k] - 1]
        I = R6.ideal(eqs + chart)
        if I.dimension() < 0:
            continue
        if I.dimension() > 0:
            raise RuntimeError('positive-dimensional family for %s %s' % (T, Pi))
        for sol in I.variety(QQbar):
            M = matrix(QQbar, [[sol[a_], sol[d_], sol[e_]], [sol[d_], sol[b_], sol[f_]],
                               [sol[e_], sol[f_], sol[c_]]])
            sols.append(M)
    return sols


def normalise(M):
    for x in M.list():
        if x != 0:
            return M / x
    raise ValueError


def is_rational(M):
    return all(x.minpoly().degree() == 1 for x in M.list())


def field_degree(M):
    from sage.all import number_field_elements_from_algebraics
    K, elts, phi = number_field_elements_from_algebraics(M.list(), minimal=True)
    return K.degree(), str(K.defining_polynomial()) if K.degree() > 1 else 'x'


def quadratic_repr(M):
    """Exact representation of a conic over a quadratic field Q(sqrt d): (d, [(a, b)]) with
    entries a + b sqrt(d), normalised so that the first non-zero entry is 1."""
    from sage.all import number_field_elements_from_algebraics, squarefree_part
    K, elts, phi = number_field_elements_from_algebraics(M.list(), minimal=True)
    assert K.degree() == 2
    dsc = K.discriminant()
    d = squarefree_part(dsc)
    sq = K(d).sqrt()
    out = []
    for x in elts:
        # x = a + b*sq
        V, from_V, to_V = K.vector_space()
        A = matrix(QQ, [list(to_V(K(1))), list(to_V(sq))]).transpose()
        a, b = A.solve_right(vector(QQ, list(to_V(x))))
        out.append((a, b))
    return int(d), out


def quad_canon(d, entries, cells=()):
    """Canonical key of a (conic over Q(sqrt d), cell set) pair under the joint action of the board
    symmetries (on the conic and the cells simultaneously) and Galois conjugation."""
    from sage.all import QuadraticField
    K = QuadraticField(d, 'r')
    r = K.gen()
    M = matrix(K, 3, 3, [a + b * r for a, b in entries])
    keys = []
    for conj in (False, True):
        Mc = M.apply_map(lambda x: x.galois_conjugate()) if conj else M
        for g in SYMS:
            perm, sg = g
            G = matrix(QQ, 3, 3)
            G[0, 0] = 1
            G[1, 1 + perm[0]] = sg[0]
            G[2, 1 + perm[1]] = sg[1]
            N = G * Mc * G.transpose()
            first = next(x for x in N.list() if x != 0)
            N = N / first
            cs = act_cells(g, cells)
            keys.append((tuple((x.list()[0], x.list()[1]) for x in N.list()), cs))
    return min(keys)


def line_points(M, c):
    """Intersection of the conic with the cell line c: ('tangent', P) or ('secant', P1, P2)."""
    l = form(c)
    # two points spanning the line l . x = 0
    basis = matrix(QQ, [list(l)]).right_kernel().basis()
    p, q = [vector(QQbar, b) for b in basis]
    A = p * M * p
    Bc = p * M * q
    C = q * M * q
    # A x^2 + 2 B x y + C y^2
    disc = Bc * Bc - A * C
    if A == 0 and Bc == 0 and C == 0:
        return ('contained',)
    from sage.all import PolynomialRing as PR
    S = PR(QQbar, 'z')
    z = S.gen()
    if A != 0:
        roots = (A * z * z + 2 * Bc * z + C).roots()
        pts = [(x * p + q, mult) for x, mult in roots]
    else:
        roots = (2 * Bc * z + C).roots()  # x/y = z with A = 0: y(2 B x + C y) = 0
        pts = [(p, 1)] + [(x * p + q, mult) for x, mult in roots]
    if disc == 0:
        return ('tangent', projkey(pts[0][0]))
    return ('secant', projkey(pts[0][0]), projkey(pts[1][0]))


def projkey(P):
    for x in P:
        if x != 0:
            Q = [y / x for y in P]
            for y in Q:
                y.exactify()
            return tuple(Q)


def gf2_rank(vecs):
    basis = []
    for v in vecs:
        for b in basis:
            if v & (1 << (b.bit_length() - 1)):
                v ^= b
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return len(basis)


def lift_data(info, A):
    """B, r, genus for the conic with intersection data info and the cell set A."""
    pts = {}
    vec = {}
    for c in A:
        d = info[c]
        if d[0] == 'tangent':
            vec[c] = 0
        else:
            v = 0
            for P in d[1:]:
                if P not in pts:
                    pts[P] = len(pts)
                v |= 1 << pts[P]
            vec[c] = v
    c0 = A[0]
    diffs = [vec[c] ^ vec[c0] for c in A[1:]]
    supp = 0
    for x in diffs:
        supp |= x
    B = bin(supp).count('1')
    r = gf2_rank(diffs)
    g = 0 if r == 0 else 1 + (2 ** r) * (B - 4) // 4
    return B, r, g, vec


def kappa_classes(M, A, vec):
    """Square classes of the relation constants of a rational conic, evaluated at rational points."""
    Mq = matrix(QQ, [[QQ(x) for x in row] for row in M.rows()])
    R3 = PolynomialRing(QQ, 'X,Y,Z')
    X = vector(R3, R3.gens())
    C = Conic(QQ, X * Mq * X)
    P = C.rational_point()
    par, _ = C.parametrization()
    # relations: even subsets n of A with sum of vec = 0 (vectors here are geometric points)
    rel = []
    Al = list(A)
    k = len(Al)
    # kernel of c -> (vec_c, 1) over F2
    allv = [(vec[c] << 1) | 1 for c in Al]
    basis = {}
    for idx, v in enumerate(allv):
        comb = 1 << idx
        while v:
            p = v.bit_length() - 1
            if p in basis:
                v ^= basis[p][0]
                comb ^= basis[p][1]
            else:
                basis[p] = (v, comb)
                break
        if v == 0:
            rel.append(comb)
    classes = set()
    S = par[0].parent()
    for comb in rel:
        cells = [Al[i] for i in range(k) if comb >> i & 1]
        val = None
        for s0 in range(1, 40):
            pt = [p(s0, 1) for p in par]
            vals = [pt[0] + c[0] * pt[1] + c[1] * pt[2] for c in cells]
            if all(x != 0 for x in vals):
                val = prod(vals)
                break
        classes.add(int(squarefree_part(val.numerator() * val.denominator())))
    classes.discard(1)
    return sorted(classes)


def act_matrix(g, M):
    perm, sg = g
    G = matrix(QQ, 3, 3)
    G[0, 0] = 1
    G[1, 1 + perm[0]] = sg[0]
    G[2, 1 + perm[1]] = sg[1]
    return G * M * G.transpose()


def act_cells(g, A):
    perm, sg = g
    return tuple(sorted((sg[0] * c[perm[0]], sg[1] * c[perm[1]]) for c in A))


def main():
    conics = []   # list of (normalised M, set of cases)
    keys = {}
    npat = 0
    for case, T, Pi in patterns():
        npat += 1
        for M in solve(T, Pi):
            Mn = normalise(M)
            k = tuple(Mn.list())
            if k not in keys:
                keys[k] = len(conics)
                conics.append((Mn, {case}))
            else:
                conics[keys[k]][1].add(case)
    rat = [M for M, cs in conics if is_rational(M)]
    alg = [M for M, cs in conics if not is_rational(M)]
    print('patterns', npat, 'smooth conics', len(conics), 'rational', len(rat), 'algebraic', len(alg))
    out = {'n_patterns': int(npat), 'n_conics': len(conics), 'n_rational': len(rat), 'n_algebraic': len(alg),
           'records': []}
    seen = set()
    for M, cases in conics:
        info = {c: line_points(M, c) for c in CELLS}
        rational = is_rational(M)
        deg, poly = (1, 'x') if rational else field_degree(M)
        for kk in (7, 8, 9):
            for A in itertools.combinations(CELLS, kk):
                if any(info[c][0] == 'contained' for c in A):
                    continue
                B, r, g, vec = lift_data(info, A)
                if g > 1:
                    continue
                Mq = M if rational else None
                if rational:
                    Mq = matrix(QQ, [[QQ(x) for x in row] for row in M.rows()])
                    den = lcm([x.denominator() for x in Mq.list()])
                    Mq = Mq * den
                    key = min((tuple(normalise(act_matrix(gg, Mq)).list()), act_cells(gg, A)) for gg in SYMS)
                    if key in seen:
                        continue
                    seen.add(key)
                rec = {'k': kk, 'cells': [list(c) for c in A], 'B': int(B), 'r': int(r), 'genus': int(g),
                       'conic_field_degree': int(deg), 'conic_field': str(poly), 'cases': sorted(cases),
                       'matrix': [str(x) for x in M.list()],
                       'tangent_cells': [list(c) for c in CELLS if info[c][0] == 'tangent']}
                if rational:
                    rec['matrix'] = [str(x) for x in Mq.list()]
                    rec['kappa_classes'] = kappa_classes(Mq, A, vec)
                else:
                    dq, ent = quadratic_repr(M)
                    rec['sqrt_d'] = dq
                    rec['matrix_exact'] = [[str(a), str(b)] for a, b in ent]
                    rec['matrix_note'] = 'entry = a + b*sqrt(d), normalised'
                    rec['canon_key'] = str(quad_canon(dq, ent, A))   # joint key (after review)
                out['records'].append(rec)
    with open(os.path.join(HERE, 'census_conics_sage.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    from collections import Counter
    for kk in (7, 8, 9):
        rs = [r for r in out['records'] if r['k'] == kk]
        rr = [r for r in rs if r['conic_field_degree'] == 1]
        print('k=%d: rational conic orbits of genus<=1: %d (kappa trivial: %d); algebraic-conic pairs (no '
              'symmetry reduction): %d by field degree %s' % (
                  kk, len(rr), sum(1 for r in rr if not r['kappa_classes']),
                  len(rs) - len(rr), dict(Counter(r['conic_field_degree'] for r in rs if r['conic_field_degree'] > 1))))


if __name__ == '__main__':
    main()
