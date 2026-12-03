"""Conic census (REPORT.md, Theorem K).

Smooth conics C with B <= 4 for some seven-cell set A.  Lemma K1 of the report reduces
them to five incidence patterns (T = cells of A tangent to C, R = transversal cells of A,
Pi = crossing points of R-lines lying on C):

  (i)   |T| >= 5                          : dual conic through 5 grid points
  (ii)  |T| = 4, R a grid-line triple, C through its triple point
  (iii) |T| = 4, R three non-concurrent cells, C through two of their 3 crossings
  (iv)  |T| = 3, R four cells, multiplicities (3,2,2) or (2,2,2,2) at Pi
  (v)   |T| = 2, R five cells, multiplicities (3,3,2,2) at Pi

For every pattern we solve "C tangent to T and through Pi" exactly (pencils by gcd of binary
quadratics, nets by Groebner bases), keep the smooth solutions, and run the genus criterion
for every cell set of size 6..9 on each rational solution.  Conics defined only over a number
field are listed with their field (they carry at most 4 rational points).

Run: .venv/bin/python search/low-degree/conics_census.py   Writes census_conics.json.
"""
import itertools
import json
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(__file__))
from lowdeg import (CELLS, SYMS, GRID_LINES, act_set, mask, complement, analyze, crossing_points,
                    conic_point, conic_param, t, u, cell_form, pari)
from curves_common import act_point, degeneracy_of_curve, follow_up, public

HERE = os.path.dirname(os.path.abspath(__file__))
X0, X1, X2, W = sp.symbols('x0 x1 x2 w')
LAM, MU = sp.symbols('lam mu')


def sym(a, b, c, d, e, f):
    return sp.Matrix([[a, d, e], [d, b, f], [e, f, c]])


SYMBASIS = [sym(*[1 if k == n else 0 for k in range(6)]) for n in range(6)]


def through(points):
    """Basis of symmetric matrices N with p^T N p = 0 for all p in points."""
    cs = sp.symbols('c0:6')
    N = sum((cs[n] * SYMBASIS[n] for n in range(6)), sp.zeros(3, 3))
    eqs = [sp.expand((sp.Matrix(p).T * N * sp.Matrix(p))[0]) for p in points]
    if not eqs:
        return list(SYMBASIS)
    Mx = sp.Matrix([[sp.Poly(e, *cs).coeff_monomial(c) for c in cs] for e in eqs])
    ns = Mx.nullspace()
    out = []
    for vec in ns:
        den = sp.ilcm(*[sp.Rational(x).q for x in vec])
        vec = [sp.Integer(x * den) for x in vec]
        out.append(sum((vec[n] * SYMBASIS[n] for n in range(6)), sp.zeros(3, 3)))
    return out


def adjq(M, w):
    return sp.expand((sp.Matrix(w).T * M.adjugate() * sp.Matrix(w))[0])


def primitive_matrix(M):
    entries = [sp.Rational(x) for x in M]
    den = sp.ilcm(*[e.q for e in entries])
    ints = [int(e * den) for e in entries]
    g = 0
    for x in ints:
        g = sp.gcd(g, x)
    ints = [x // int(g) for x in ints]
    for x in ints:
        if x != 0:
            if x < 0:
                ints = [-y for y in ints]
            break
    return sp.Matrix(3, 3, ints)


def key_of(M):
    return tuple(int(x) for x in primitive_matrix(M))


def act_matrix(g, M):
    perm, sg = g
    G = sp.zeros(3, 3)
    G[0, 0] = 1
    # (S, D) -> (sg0 * SD[perm0], sg1 * SD[perm1])
    G[1, 1 + perm[0]] = sg[0]
    G[2, 1 + perm[1]] = sg[1]
    return G * M * G.T


def canon_matrix(M):
    return min(key_of(act_matrix(g, M)) for g in SYMS)


# ------------------------------------------------------------------ solvers

def solve_pencil(basis, qconds, dual):
    """basis: two matrices; qconds: vectors w with w^T adj(F) w = 0 required.
    Returns list of ('rational', primal matrix) / ('algebraic', factor, degree) / ('family',)."""
    assert len(basis) == 2
    F = LAM * basis[0] + MU * basis[1]
    polys = [adjq(F, w) for w in qconds]
    det = sp.expand(F.det())
    if det == 0:
        return []
    g = sp.Integer(0)
    for p in polys:
        g = sp.gcd(g, p)
    if g == 0:
        return [('family', F)]
    g = sp.expand(g)
    if g.is_number:
        return []
    out = []
    for f, e in sp.factor_list(g, LAM, MU)[1]:
        # discard factors whose roots make F singular
        if sp.div(sp.Poly(det, LAM, MU), sp.Poly(f, LAM, MU))[1].is_zero:
            continue  # the roots of f give singular members
        deg = sp.Poly(f, LAM, MU).total_degree()
        if deg == 1:
            sol = sp.solve(f.subs(MU, 1), LAM)
            if sol:
                Fs = F.subs({LAM: sol[0], MU: 1})
            else:  # f = mu
                Fs = F.subs({LAM: 1, MU: 0})
            M = Fs.adjugate() if dual else Fs
            out.append(('rational', primitive_matrix(M)))
        else:
            out.append(('algebraic', str(f), deg))
    return out


def zero_dim_solutions(eqs, vars_):
    """Rational points and algebraic factors of a zero-dimensional system (lex Groebner basis,
    last variable eliminated first). Returns (list of rational dicts, list of algebraic factors,
    flag for positive dimension)."""
    eqs = [sp.expand(e) for e in eqs if sp.expand(e) != 0]
    if not vars_:
        return ([{}] if not eqs else []), [], False
    G = sp.groebner(eqs, *vars_, order='lex', domain='QQ')
    if list(G.exprs) == [1]:
        return [], [], False
    if not G.is_zero_dimensional:
        return [], [], True
    x = vars_[-1]
    uni = [p for p in G.exprs if p.free_symbols <= {x}]
    rat, alg, fam = [], [], False
    for f, e in sp.factor_list(uni[0], x)[1]:
        if sp.degree(f, x) == 1:
            root = sp.solve(f, x)[0]
            sub = [sp.expand(p.subs(x, root)) for p in eqs]
            r2, a2, f2 = zero_dim_solutions(sub, vars_[:-1])
            rat += [{**d, x: root} for d in r2]
            alg += a2
            fam = fam or f2
        else:
            alg.append(str(f))
    return rat, alg, fam


def solve_net(basis, qconds, dual):
    """basis: three matrices. Groebner bases with Rabinowitsch for det != 0 on the three charts."""
    assert len(basis) == 3
    out = []
    charts = [({X0: 1}, [X1, X2]), ({X0: 0, X1: 1}, [X2]), ({X0: 0, X1: 0, X2: 1}, [])]
    Fgen = X0 * basis[0] + X1 * basis[1] + X2 * basis[2]
    for sub, vars_ in charts:
        F = Fgen.subs(sub)
        det = sp.expand(F.det())
        if det == 0:
            continue
        eqs = [adjq(F, w) for w in qconds] + [sp.expand(W * det - 1)]
        rat, alg, fam = zero_dim_solutions(eqs, [W] + vars_)
        if fam:
            out.append(('family', 'net chart %s' % sub))
        for d in rat:
            Fs = F.subs({k: v for k, v in d.items() if k != W})
            out.append(('rational', primitive_matrix(Fs.adjugate() if dual else Fs)))
        for f in alg:
            out.append(('algebraic', f, 'net'))
    return out


# ------------------------------------------------------------------ patterns

def general_position(cells):
    s = set(cells)
    return not any(set(L) <= s for L in GRID_LINES)


def crossing(c1, c2):
    a, b = cell_form(c1), cell_form(c2)
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def concurrent(cs):
    return any(set(cs) <= set(L) for L in GRID_LINES)


def collinear3(p, q, r):
    return sp.Matrix([p, q, r]).det() == 0


def patterns():
    """Yield (case, T, Pi) with T tangent cells (dual points) and Pi primal points."""
    cp = crossing_points()
    triple_of = {}
    for P, cs in cp.items():
        if len(cs) == 3:
            triple_of[cs] = P
    # (i)
    for T in itertools.combinations(CELLS, 5):
        if general_position(T):
            yield ('i', T, ())
    # (ii)
    for L in GRID_LINES:
        P = triple_of[tuple(sorted(L))]
        rest = [c for c in CELLS if c not in L]
        for T in itertools.combinations(rest, 4):
            if general_position(T):
                yield ('ii', T, (P,))
    # (iii)
    for R in itertools.combinations(CELLS, 3):
        if concurrent(R):
            continue
        pts = [crossing(R[0], R[1]), crossing(R[1], R[2]), crossing(R[0], R[2])]
        rest = [c for c in CELLS if c not in R]
        for Pi in itertools.combinations(pts, 2):
            for T in itertools.combinations(rest, 4):
                if general_position(T):
                    yield ('iii', T, Pi)
    # (iv) (3,2,2)
    for L in GRID_LINES:
        P = triple_of[tuple(sorted(L))]
        for l4 in CELLS:
            if l4 in L:
                continue
            for a, b in itertools.combinations(L, 2):
                Pi = (P, crossing(l4, a), crossing(l4, b))
                R = tuple(L) + (l4,)
                rest = [c for c in CELLS if c not in R]
                for T in itertools.combinations(rest, 3):
                    if general_position(T):
                        yield ('iv322', T, Pi)
    # (iv) (2,2,2,2): 4-cycle of R-lines
    for R in itertools.combinations(CELLS, 4):
        rest = [c for c in CELLS if c not in R]
        for order in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3)):
            cyc = [R[k] for k in order]
            Pi = tuple(crossing(cyc[k], cyc[(k + 1) % 4]) for k in range(4))
            for T in itertools.combinations(rest, 3):
                if general_position(T):
                    yield ('iv2222', T, Pi)
    # (v) (3,3,2,2): two grid lines sharing a cell
    for L1, L2 in itertools.combinations(GRID_LINES, 2):
        common = set(L1) & set(L2)
        if len(common) != 1:
            continue
        P1, P2 = triple_of[tuple(sorted(L1))], triple_of[tuple(sorted(L2))]
        a = [c for c in L1 if c not in common]
        b = [c for c in L2 if c not in common]
        R = set(L1) | set(L2)
        rest = [c for c in CELLS if c not in R]
        for match in (((a[0], b[0]), (a[1], b[1])), ((a[0], b[1]), (a[1], b[0]))):
            Pi = (P1, P2, crossing(*match[0]), crossing(*match[1]))
            for T in itertools.combinations(rest, 2):
                yield ('v', T, Pi)


def solve_pattern(T, Pi):
    """All smooth conics tangent to the cell lines of T and passing through the points Pi."""
    Tv = [cell_form(c) for c in T]
    Pv = [tuple(p) for p in Pi]
    # degenerate point sets (repeated points, 3 collinear points) handled by the solvers:
    if len(set(Pv)) < len(Pv):
        Pv = list(dict.fromkeys(Pv))
    if len(Tv) >= len(Pv):
        basis = through(Tv)          # dual conics N through the dual points of T
        qconds, dual = Pv, True      # P on C  <=>  P^T adj(N) P = 0
    else:
        basis = through(Pv)          # primal conics through Pi
        qconds, dual = Tv, False     # l tangent <=> l^T adj(M) l = 0
    nb = len(basis)
    if nb == 1:
        M = basis[0]
        if M.det() == 0:
            return []
        ok = all(adjq(M, w) == 0 for w in qconds)
        return [('rational', primitive_matrix(M.adjugate() if dual else M))] if ok else []
    if nb == 2:
        return solve_pencil(basis, qconds, dual)
    if nb == 3:
        return solve_net(basis, qconds, dual)
    if nb == 0:
        return []
    raise ValueError('family of dimension %d' % (nb - 1))


def main():
    t0 = time.time()
    found = {}      # canonical key -> data
    algebraic = []
    families = []
    ncases = {}
    for case, T, Pi in patterns():
        ncases[case] = ncases.get(case, 0) + 1
        for sol in solve_pattern(T, Pi):
            if sol[0] == 'rational':
                M = sol[1]
                k = key_of(M)
                if k not in found:
                    found[k] = {'matrix': M, 'cases': set()}
                found[k]['cases'].add(case)
            elif sol[0] == 'algebraic':
                algebraic.append({'case': case, 'T': T, 'Pi': Pi, 'factor': sol[1], 'degree': sol[2]})
            else:
                families.append({'case': case, 'T': T, 'Pi': Pi, 'family': str(sol[1])})
    print('patterns:', ncases, 'rational conics:', len(found), 'algebraic:', len(algebraic),
          'families:', len(families), '%.0fs' % (time.time() - t0))
    # group rational conics into symmetry orbits
    orbits = {}
    for k, dat in found.items():
        ck = canon_matrix(dat['matrix'])
        orbits.setdefault(ck, []).append(k)
    print('rational smooth conics:', len(found), 'orbits:', len(orbits))
    records = []
    seen = set()
    m_, S_, D_ = sp.symbols('m S D')
    for ck, members in sorted(orbits.items()):
        M = sp.Matrix(3, 3, list(ck))
        eq = sp.expand((sp.Matrix([m_, S_, D_]).T * M * sp.Matrix([m_, S_, D_]))[0])
        P = conic_point(2 * M)
        conic_info = {'type': 'conic', 'matrix': [int(x) for x in M], 'equation': str(eq) + ' = 0',
                      'orbit_size': len({key_of(act_matrix(g, M)) for g in SYMS}),
                      'found_in_cases': sorted(set().union(*[found[k]['cases'] for k in members if k in found])),
                      'tangent_cells': [list(c) for c in CELLS if adjq(M, cell_form(c)) == 0]}
        if P is None:
            conic_info['rational_point'] = None
            records.append({'curve': conic_info, 'note': 'conic without rational point'})
            continue
        X = conic_param(M, P, (t, u))
        conic_info['param'] = [str(x) for x in X]
        conic_info['rational_point'] = [str(x) for x in P]
        degen = degeneracy_of_curve(tuple(X))
        for kk in (6, 7, 8, 9):
            for A in itertools.combinations(CELLS, kk):
                key = min((key_of(act_matrix(g, M)), act_set(g, A)) for g in SYMS)
                if key in seen:
                    continue
                res = analyze(tuple(X), A)
                if 'in_cell_line' in res or res['genus'] > 1:
                    continue
                seen.add(key)
                rec = {'curve': conic_info, 'k': kk, 'complement': [list(c) for c in complement(A)],
                       'orbit_key': [list(key[0]), [list(c) for c in key[1]]], 'degenerate': degen}
                rec.update(public(res))
                rec.update(follow_up(tuple(X), A, res))
                records.append(rec)
    out = {'description': 'Smooth conics with a lift of genus <= 1 to X_A for some 7-cell set A '
                          '(complete list for |A| >= 7, see REPORT.md Theorem K); one record per '
                          'orbit of (conic, A) under the board symmetries.',
           'pattern_counts': ncases, 'n_rational_conics': len(found), 'n_orbits': len(orbits),
           'algebraic_solutions': [{**a, 'T': [list(c) for c in a['T']], 'Pi': [list(p) for p in a['Pi']]}
                                   for a in algebraic],
           'families': [{**f, 'T': [list(c) for c in f['T']], 'Pi': [list(p) for p in f['Pi']]}
                        for f in families],
           'records': records}
    with open(os.path.join(HERE, 'census_conics.json'), 'w') as f:
        json.dump(out, f, indent=1, default=str)
    for kk in (6, 7, 8, 9):
        rs = [r for r in records if r.get('k') == kk]
        print('k=%d: %d (conic, A) orbits of genus<=1; over Q: %d; nondeg over Q: %d' % (
            kk, len(rs), sum(1 for r in rs if r['components_over_Q']),
            sum(1 for r in rs if r['components_over_Q'] and not r['degenerate'])))
        if kk >= 7:
            for r in rs:
                print('   ', r['curve']['equation'], r['mask'], 'r', r['r'], 'B', r['B'], 'g', r['genus'],
                      'field', r['field_generators'], r.get('tower', ''),
                      r.get('genus_one', {}).get('rank_bounds', ''),
                      'NONDEG-SAMPLE' if r.get('nondegenerate_sample_found') else '')
    print('time %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
