"""The plane case (P^2): all conics on X_A for every seven-, eight- and nine-cell configuration A.

Theorem LS-plane (REPORT.md section 2): a conic on X_A (|A| >= 7) is either
  (I)  a component of the preimage of a line on a six-cell K3 surface X_{A \\ {d}} whose span contains the
       coordinate point e_d; such lines lie over a smooth conic tangent to six cell lines (only Carlson's
       two conics) or over a line through two triple points of A \\ {d}; or
  (II) a component of the lift of a plane line meeting the cell lines of A (not vanishing on it) in
       exactly three points.
This script enumerates both families exactly, merges them (type I over a line is a special case of II),
and writes one record per (curve orbit, cell set) to conics.json. Run:
  .venv/bin/python search/linear-sections/planes.py      (about a minute; exact)
"""
import itertools
import json
import os

import sympy as sp

from ls_common import (CELLS, SYMS, act, act_set, act_point, form, lform, m, S, D, relations,
                       crossing_points, sqfree_class, F2_span_classes, load_configs, config_name,
                       board_picture, key, HERE, collinear)

t, u = sp.symbols('t u')
CONFIGS = load_configs()


# ------------------------------------------------------------------ smooth conics tangent to 6 lines
def conic_through_dual_points(cells):
    """Dual conic (sym 3x3 matrix N) through the points (1,i,j) of the cells, or None."""
    a = sp.symbols('n0:6')
    Nm = sp.Matrix([[a[0], a[3], a[4]], [a[3], a[1], a[5]], [a[4], a[5], a[2]]])
    eqs = []
    for c in cells:
        w = sp.Matrix(form(c))
        eqs.append(sp.expand((w.T * Nm * w)[0]))
    M = sp.Matrix([[sp.Poly(e, *a).coeff_monomial(x) for x in a] for e in eqs])
    ns = M.nullspace()
    return ns, Nm, a


def six_tangent_conics():
    out = []
    for A6 in itertools.combinations(CELLS, 6):
        if any(collinear(T) for T in itertools.combinations(A6, 3)):
            continue  # a smooth conic has at most two tangents through a point
        ns, Nm, a = conic_through_dual_points(A6)
        if len(ns) != 1:
            continue
        v = ns[0]
        N = Nm.subs(dict(zip(a, v)))
        if N.det() == 0:
            continue
        P = N.inv()  # primal conic matrix (up to scale)
        den = sp.ilcm(*[sp.fraction(x)[1] for x in P])
        P = P * den
        g = sp.igcd(*[int(x) for x in P])
        P = P / g
        X = sp.Matrix([m, S, D])
        eq = sp.expand((X.T * P * X)[0])
        out.append((tuple(sorted(A6)), eq))
    return out


def rational_param_of_conic(eq):
    """Parametrise a conic over Q with a rational point (search small points)."""
    pt = None
    rng = range(-6, 7)
    for p in itertools.product(rng, repeat=3):
        if p == (0, 0, 0):
            continue
        if eq.subs({m: p[0], S: p[1], D: p[2]}) == 0:
            pt = p
            break
    assert pt is not None
    # lines through pt: pt + k*(direction in a complementary plane)
    w, k = sp.symbols('w k')
    # pick two vectors completing pt to a basis
    basis = [sp.Matrix(pt)]
    for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
        M = sp.Matrix.hstack(*basis, sp.Matrix(e))
        if M.rank() == len(basis) + 1:
            basis.append(sp.Matrix(e))
        if len(basis) == 3:
            break
    vec = w * basis[0] + k * (t * basis[1] + u * basis[2])
    ex = sp.expand(eq.subs({m: vec[0], S: vec[1], D: vec[2]}))
    P = sp.Poly(ex, k)
    c1 = P.coeff_monomial(k)
    c2 = P.coeff_monomial(k**2)
    sol = {w: c2, k: sp.expand(-c1 / w)}
    par = [sp.expand(x.subs(sol)) for x in vec]
    g = sp.gcd(sp.gcd(par[0], par[1]), par[2])
    par = [sp.expand(sp.cancel(x / g)) for x in par]
    assert sp.expand(eq.subs({m: par[0], S: par[1], D: par[2]})) == 0
    return par


def restriction_data(par, A):
    """For a conic parametrisation: per cell, (tangent?, constant, square root form) or transversal."""
    out = {}
    for c in A:
        f = sp.expand(lform(c, par))
        const, facs = sp.factor_list(f, t, u)
        if len(facs) == 1 and facs[0][1] == 2:
            out[c] = ('tangent', sp.Rational(const), sp.expand(facs[0][0]))
        else:
            out[c] = ('transversal', f)
    return out


# ------------------------------------------------------------------ lines through crossing points
def lines_through_crossings():
    pts = crossing_points()
    P = list(pts)
    lines = set()
    for p1, p2 in itertools.combinations(P, 2):
        v = sp.Matrix(p1).cross(sp.Matrix(p2))
        g = sp.igcd(*[int(x) for x in v])
        v = [int(x) // g for x in v]
        for x in v:
            if x != 0:
                if x < 0:
                    v = [-y for y in v]
                break
        lines.add(tuple(v))
    return sorted(lines)


def line_basis(L):
    """Two integer points spanning the line L (coefficient vector of a m + b S + c D = 0)."""
    M = sp.Matrix([L])
    ns = M.nullspace()
    out = []
    for v in ns:
        den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
        out.append([int(x * den) for x in v])
    return out


def line_classes(L, A):
    """Group the cells of A by their zero on the line L. Returns (classes, vanishing cells, restr)."""
    P, Q = line_basis(L)
    restr = {}
    vanish = []
    for c in A:
        vc = (sp.Integer(lform(c, P)), sp.Integer(lform(c, Q)))  # l_c(sP + tQ) = s*vc0 + t*vc1
        if vc == (0, 0):
            vanish.append(c)
        else:
            restr[c] = vc
    classes = []
    for c, vc in restr.items():
        for cl in classes:
            v0 = restr[cl[0]]
            if v0[0] * vc[1] - v0[1] * vc[0] == 0:
                cl.append(c)
                break
        else:
            classes.append([c])
    return classes, vanish, restr, (P, Q)


def ratio(v, w):
    """v = q w for proportional pairs; return q."""
    if w[0] != 0:
        return sp.Rational(v[0], w[0])
    return sp.Rational(v[1], w[1])


def line_equation(L):
    return sp.expand(L[0] * m + L[1] * S + L[2] * D)


def degeneracy_of_line(L, A):
    """Degeneracy of the boards over the line: cell line (some entry zero) or equal-entries line."""
    reasons = []
    classes, vanish, restr, _ = line_classes(L, CELLS)
    for c in CELLS:
        if c in vanish:
            reasons.append('entry %s vanishes' % (c,))
    for cl in classes:
        for c1, c2 in itertools.combinations(cl, 2):
            if ratio(restr[c1], restr[c2]) == 1:
                reasons.append('entries %s and %s equal' % (c1, c2))
    return reasons


def conic_is_soluble_over_Q(coeffs):
    """Diagonal conic sum a_i X_i^2 = 0 over Q: soluble? (via PARI qfsolve)."""
    import cypari2
    pari = cypari2.Pari()
    M = pari.matdiagonal([int(x) for x in coeffs])
    r = pari.qfsolve(M)
    return r.type() == 't_COL', str(r)


def type2_records(A, name):
    """Conics over lines with N = 3 (cells of A not vanishing on the line)."""
    recs = []
    seen = set()
    for L in lines_through_crossings():
        classes, vanish, restr, (P, Q) = line_classes(L, A)
        if len(classes) != 3 or len(vanish) > 1:
            continue
        # orbit key under the stabiliser of A
        okey = None
        for g in SYMS:
            if act_set(g, A) != tuple(sorted(A)):
                continue
            # line transforms like a point under signed permutations
            Lg = act_point(g, L)
            Lg = tuple(int(x) for x in Lg)
            for x in Lg:
                if x != 0:
                    if x < 0:
                        Lg = tuple(-y for y in Lg)
                    break
            okey = min(okey, Lg) if okey else Lg
        if okey in seen:
            continue
        seen.add(okey)
        kap = []
        for cl in classes:
            for c in cl[1:]:
                kap.append(ratio(restr[c], restr[cl[0]]))
        grp = F2_span_classes(kap) if kap else [1]
        reps = [cl[0] for cl in classes]
        # one linear relation among the three representative restrictions
        M = sp.Matrix([[restr[c][0] for c in reps], [restr[c][1] for c in reps]])
        rel = M.nullspace()[0]
        den = sp.ilcm(*[sp.fraction(x)[1] for x in rel])
        rel = [int(x * den) for x in rel]
        ncells = len(A) - len(vanish)
        comps = 2 ** (ncells - 1 - 2)
        degen = degeneracy_of_line(L, A)
        rec = {
            'cells': key(A), 'config': name, 'board': board_picture(A),
            'kind': 'conic', 'span_dim': 2, 'degree_P6': 2, 'genus': 0,
            'construction': 'II: lift of a plane line with N = 3 (r = 2)',
            'plane_image': str(line_equation(L)) + ' = 0', 'plane_degree': 1, 'map_degree': 4,
            'zero_classes': [[list(c) for c in cl] for cl in classes],
            'vanishing_cells': [list(c) for c in vanish],
            'proportionality_constants': [str(k) for k in kap],
            'square_class_group': grp,
            'field_of_definition': field_name(grp),
            'components_in_orbit': comps,
            'equations': 'x_c = sqrt(kappa_c) x_rep(c) within each zero class; conic '
                         + ' + '.join('(%d) X_%s^2' % (rel[i], reps[i]) for i in range(3)) + ' = 0 '
                         '(X = root of the class representative)',
            'degenerate': bool(degen),
            'degeneracy': degen,
        }
        if grp == [1]:
            sol, pt = conic_is_soluble_over_Q(rel)
            rec['rational_points'] = 'P^1 over Q (point %s)' % pt if sol else 'none (conic insoluble over Q)'
        else:
            rec['rational_points'] = ('no component is defined over Q; rational points of X_A on these '
                                      'curves lie over the crossing points of the line')
        recs.append(rec)
    return recs


def field_name(grp):
    gens = [g for g in grp if g != 1]
    if not gens:
        return 'Q'
    # pick an F2 basis
    basis = []
    span = {1}
    for g in sorted(gens, key=abs):
        if g not in span:
            basis.append(g)
            span |= {sqfree_class(x * g) for x in span}
    return 'Q(' + ', '.join('sqrt(%d)' % g for g in basis) + ')'


def type1_records(A, name, tconics):
    recs = []
    for A6, eq in tconics:
        if not set(A6) <= set(A):
            continue
        extra = [c for c in A if c not in A6]
        par = rational_param_of_conic(eq)
        data = restriction_data(par, A)
        kap = [data[c][1] / data[A6[0]][1] for c in A6]
        grp = F2_span_classes(kap)
        trans = [c for c in extra if data[c][0] == 'transversal']
        tang_extra = [c for c in extra if data[c][0] == 'tangent']
        assert not tang_extra
        if len(extra) != 1:
            # eight or nine cells: the preimage of a K3 line under two more square roots has
            # genus >= 1 (r = 2, B = 4) - not a conic; recorded by the P^3 pencil theorem.
            continue
        dcell = extra[0]
        rec = {
            'cells': key(A), 'config': name, 'board': board_picture(A),
            'kind': 'conic', 'span_dim': 2, 'degree_P6': 2, 'genus': 0,
            'construction': 'I: preimage of a line of the K3 surface X_{A minus %s} over a conic tangent to six '
                            'cell lines; e_%s lies in the span' % (dcell, dcell),
            'plane_image': str(eq) + ' = 0', 'plane_degree': 2, 'map_degree': 2,
            'tangent_cells': [list(c) for c in A6], 'transversal_cells': [list(dcell)],
            'conic_param': [str(x) for x in par],
            'tangency_constants': {str(c): str(data[c][1]) for c in A6},
            'square_class_group': grp, 'field_of_definition': field_name(grp),
            'components_in_orbit': 32,
            'equations': 'x_c = eps_c sqrt(k_c) w_c(t,u) for c in A minus d (l_c|conic = k_c w_c^2), '
                         'x_d^2 = l_d(param(t,u))',
            'l_d_on_conic': str(sp.factor(lform(dcell, par))),
            'degenerate': False,
            'degeneracy': [],
            'rational_points': 'no component is defined over Q (square class 3); rational points of X_A on '
                               'them lie over the two points where l_d meets the conic',
        }
        recs.append(rec)
    return recs


def main():
    tconics = six_tangent_conics()
    out = {'six_tangent_conics': [{'cells': [list(c) for c in A6], 'equation': str(eq) + ' = 0'}
                                  for A6, eq in tconics]}
    lines = lines_through_crossings()
    out['lines_through_two_crossings'] = len(lines)
    recs = []
    for name, A in sorted(CONFIGS.items()):
        if len(A) < 7:
            continue
        r1 = type1_records(A, name, tconics)
        r2 = type2_records(A, name)
        recs += r1 + r2
    out['records'] = recs
    summary = {}
    for r in recs:
        s = summary.setdefault(r['config'], {'type_I': 0, 'type_II': 0, 'non_degenerate': 0, 'over_Q': 0,
                                             'non_degenerate_over_Q': 0})
        s['type_I' if r['construction'].startswith('I:') else 'type_II'] += 1
        s['non_degenerate'] += (not r['degenerate'])
        s['over_Q'] += (r['field_of_definition'] == 'Q')
        s['non_degenerate_over_Q'] += (not r['degenerate'] and r['field_of_definition'] == 'Q')
    out['summary_orbits_per_config'] = summary
    with open(os.path.join(HERE, 'conics.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print(json.dumps(out['six_tangent_conics'], indent=1))
    print('lines through two crossings:', len(lines))
    print(json.dumps(summary, indent=1))
    for r in recs:
        print(r['config'], r['construction'][:3], r['plane_image'], r['field_of_definition'],
              'degenerate' if r['degenerate'] else 'NON-DEGENERATE', r['degeneracy'][:2], r.get('rational_points', '')[:40])


if __name__ == '__main__':
    main()
