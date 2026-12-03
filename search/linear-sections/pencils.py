"""The P^3 pencil case: every curve C on X_A (|A| >= 7) whose span L is a P^3 and for which the four
restricted quadrics span a pencil (this holds for every curve of degree 4 spanning a P^3: elliptic quartics
and nodal or cuspidal rational quartics).

Theorem LS-P3 (REPORT.md section 3): the plane image of C is a line, or L contains two coordinate points
e_b, e_b' and C lies over a line of the quartic del Pezzo surface X_{A minus {b, b'}} whose plane image
is the conic tangent to the five cell lines of A minus {b, b'}.

So the curves are
  (L) components of lifts of plane lines meeting the cell lines of A in N = 4 points (genus 1, degree 4);
  (K) components of the preimage of a line of X_{A5} (A5 subset of A, five cells, no three collinear) over
      the conic Gamma tangent to the five lines, for |A| = 7 with both other cells transversal
      (genus 1 if their four intersection points with Gamma are distinct, genus 0 if two coincide), and for
      |A| = 8 only when A5 extends to a six-tangent set (Carlson's conic) inside A.
For each: field of definition (square-class group), degeneracy, a model over Q of the abstract curve,
its Jacobian (Weierstrass model, conductor) and ranks of the quadratic twists (PARI ellrank), hence the
rank over the field of definition. Writes pencils.json. Run:
  .venv/bin/python search/linear-sections/pencils.py      (a few minutes; exact)
"""
import itertools
import json
import os

import sympy as sp
import cypari2

from ls_common import (CELLS, SYMS, act_set, act_point, form, lform, m, S, D, sqfree_class,
                       F2_span_classes, load_configs, board_picture, key, HERE, collinear)
from planes import (lines_through_crossings, line_classes, ratio, line_equation, degeneracy_of_line,
                    conic_through_dual_points, rational_param_of_conic, field_name, six_tangent_conics)

pari = cypari2.Pari()
pari.allocatemem(400 * 10**6, silent=True)
t, u, lam, mu = sp.symbols('t u lam mu')
CONFIGS = load_configs()


def jacobian_data(g_quartic, grp):
    """g_quartic: binary quartic in (lam, mu) with Jac(C) = Jac(y^2 = g). grp: square-class group of K."""
    g = sp.expand(g_quartic.subs(mu, 1))
    gp = pari(str(g).replace('**', '^').replace('lam', 'x'))
    E = pari.ellinit(pari.ellfromeqn(pari('y^2') - gp))
    E = pari.ellminimalmodel(E)
    c4, c6 = E[9], E[10]
    out = {'quartic': 'y^2 = ' + str(sp.factor(g_quartic)),
           'weierstrass': [str(x) for x in E[:5]], 'j': str(E[12]),
           'conductor': str(pari.ellglobalred(E)[0]), 'twists': {}}
    lo = hi = 0
    for dtw in grp:
        Et = pari.ellminimalmodel(pari.ellinit([0, 0, 0, -27 * c4 * dtw**2, -54 * c6 * dtw**3]))
        rk = pari.ellrank(Et)
        out['twists'][str(dtw)] = {'weierstrass': [str(x) for x in Et[:5]],
                                   'conductor': str(pari.ellglobalred(Et)[0]),
                                   'rank_bounds': [int(rk[0]), int(rk[1])]}
        lo += int(rk[0])
        hi += int(rk[1])
    out['rank_over_K_bounds'] = [lo, hi]
    out['rank_over_Q_of_this_model_bounds'] = out['twists']['1']['rank_bounds']
    return out


def det_quartic_diag(alphas, betas):
    return sp.expand(sp.prod([lam * a + mu * b for a, b in zip(alphas, betas)]))


# ------------------------------------------------------------------------------- (L) lines, N = 4
def line_records(A, name):
    recs = []
    seen = set()
    for Lc in lines_through_crossings():
        classes, vanish, restr, (P, Q) = line_classes(Lc, A)
        if len(classes) != 4 or len(vanish) > 1:
            continue
        okey = None
        for g in SYMS:
            if act_set(g, A) != tuple(sorted(A)):
                continue
            Lg = tuple(int(x) for x in act_point(g, Lc))
            for x in Lg:
                if x != 0:
                    if x < 0:
                        Lg = tuple(-y for y in Lg)
                    break
            okey = min(okey, Lg) if okey else Lg
        if okey in seen:
            continue
        seen.add(okey)
        kap = [ratio(restr[c], restr[cl[0]]) for cl in classes for c in cl[1:]]
        grp = F2_span_classes(kap) if kap else [1]
        reps = [cl[0] for cl in classes]
        M = sp.Matrix([[restr[c][0] for c in reps], [restr[c][1] for c in reps]])
        ns = M.nullspace()
        rels = []
        for v in ns:
            den = sp.ilcm(*[sp.fraction(x)[1] for x in v])
            rels.append([sp.Integer(x * den) for x in v])
        g4 = det_quartic_diag(rels[0], rels[1])
        degen = degeneracy_of_line(Lc, A)
        ncells = len(A) - len(vanish)
        rec = {'cells': key(A), 'config': name, 'board': board_picture(A), 'kind': 'genus-one quartic',
               'span_dim': 3, 'degree_P6': 4, 'genus': 1,
               'construction': 'L: lift of a plane line with N = 4 (r = 3)',
               'plane_image': str(line_equation(Lc)) + ' = 0', 'plane_degree': 1, 'map_degree': 8,
               'zero_classes': [[list(c) for c in cl] for cl in classes],
               'vanishing_cells': [list(c) for c in vanish],
               'proportionality_constants': [str(k) for k in kap],
               'square_class_group': grp, 'field_of_definition': field_name(grp),
               'components_in_orbit': 2 ** (ncells - 1 - 3),
               'model_over_Q': 'X_j^2 = l_rep(j) on the line, i.e. ' + '; '.join(
                   ' + '.join('(%s)X%d^2' % (r[i], i + 1) for i in range(4)) + ' = 0' for r in rels),
               'degenerate': bool(degen), 'degeneracy': degen}
        rec['jacobian'] = jacobian_data(g4, grp)
        recs.append(rec)
    return recs


# ------------------------------------------------------------------------------- (K) conics, 5 tangencies
def five_tangent_conics():
    out = []
    for A5 in itertools.combinations(CELLS, 5):
        if any(collinear(T) for T in itertools.combinations(A5, 3)):
            continue
        ns, Nm, a = conic_through_dual_points(A5)
        assert len(ns) == 1
        N = Nm.subs(dict(zip(a, ns[0])))
        assert N.det() != 0
        P = N.inv()
        den = sp.ilcm(*[sp.fraction(x)[1] for x in P])
        P = P * den
        g = sp.igcd(*[int(x) for x in P])
        P = P / g
        X = sp.Matrix([m, S, D])
        out.append((tuple(sorted(A5)), sp.expand((X.T * P * X)[0])))
    return out


def has_rational_point(eq):
    """Conic over Q: decide solubility with PARI qfsolve."""
    Mq = sp.hessian(eq, (m, S, D)) / 2
    den = sp.ilcm(*[sp.fraction(x)[1] for x in Mq])
    Mq = Mq * den
    M = pari.matrix(3, 3, [int(x) for x in Mq])
    r = pari.qfsolve(M)
    return r.type() == 't_COL'


def conic_orbit_key(eq, A):
    keys = []
    for g in SYMS:
        if act_set(g, A) != tuple(sorted(A)):
            continue
        img = act_point(g, (m, S, D))
        e2 = sp.Poly(sp.expand(eq.subs({m: img[0], S: img[1], D: img[2]}, simultaneous=True)), m, S, D)
        cf = [int(x) for x in [e2.coeff_monomial(mon) for mon in (m**2, S**2, D**2, m*S, m*D, S*D)]]
        g0 = sp.igcd(*cf)
        cf = [x // g0 for x in cf]
        if [x for x in cf if x][0] < 0:
            cf = [-x for x in cf]
        keys.append(tuple(cf))
    return min(keys)


def conic_records(A, name, fconics):
    recs = []
    seen = set()
    for A5, eq in fconics:
        if not set(A5) <= set(A):
            continue
        ok_ = conic_orbit_key(eq, A)
        if ok_ in seen:
            continue
        seen.add(ok_)
        extra = [c for c in A if c not in A5]
        if not has_rational_point(eq):
            par = None
        else:
            par = rational_param_of_conic(eq)
        # tangency / transversality of the extra cells, decided on the dual conic: tangent iff dual point on it
        ns, Nm, a = conic_through_dual_points(A5)
        N = Nm.subs(dict(zip(a, ns[0])))
        tang_extra = [c for c in extra if (sp.Matrix(form(c)).T * N * sp.Matrix(form(c)))[0] == 0]
        trans = [c for c in extra if c not in tang_extra]
        if len(A) == 7 and tang_extra:
            continue  # six tangencies: the preimage splits into the type I conics of Theorem LS-plane
        if len(A) == 8 and len(tang_extra) != 1:
            continue  # r = 3: degree 8, not a P^3 curve
        if len(A) == 9:
            continue
        T = list(A5) + tang_extra
        rec = {'cells': key(A), 'config': name, 'board': board_picture(A), 'span_dim': 3, 'degree_P6': 4,
               'construction': 'K: preimage of a line of the del Pezzo surface X_{A5} over the conic tangent '
                               'to five cell lines; span contains e_c for the two transversal cells c',
               'plane_image': str(eq) + ' = 0', 'plane_degree': 2, 'map_degree': 4,
               'tangent_cells': [list(c) for c in T], 'transversal_cells': [list(c) for c in trans],
               'conic_has_Q_point': par is not None, 'components_in_orbit': 2 ** (len(A) - 1 - 2)}
        if par is None:
            rec['note'] = 'conic without rational point: no rational board at all'
            recs.append(rec)
            continue
        kap = {}
        for c in T:
            f = sp.expand(lform(c, par))
            const, facs = sp.factor_list(f, t, u)
            assert len(facs) == 1 and facs[0][1] == 2, (c, f)
            kap[c] = sp.Rational(const)
        grp = F2_span_classes([kap[c] / kap[T[0]] for c in T])
        f1, f2 = [sp.expand(lform(c, par)) for c in trans]
        # B = number of geometric points of Gamma where l_c or l_c' vanishes to odd order
        oddfacs = set()
        for f in (f1, f2):
            for fac, e in sp.factor_list(f, t, u)[1]:
                if e % 2 == 1:
                    fac = sp.Poly(fac, t, u)
                    fac = fac.monic() if fac.LC() != 0 else fac
                    oddfacs.add(fac.as_expr())
        Bn = sum(sp.Poly(fac, t, u).total_degree() for fac in oddfacs)
        r = 2
        genus = 1 + 2**(r - 2) * (Bn - 4)
        rec.update({'kind': 'genus-one quartic' if genus == 1 else 'rational quartic', 'genus': genus,
                    'B': Bn, 'r': r, 'conic_param': [str(x) for x in par],
                    'tangency_constants': {str(c): str(kap[c]) for c in T},
                    'square_class_group': grp, 'field_of_definition': field_name(grp),
                    'transversal_forms_on_conic': [str(sp.factor(f1)), str(sp.factor(f2))],
                    'degenerate': False, 'degeneracy': []})
        # The component: x_c^2 = rho l_c for all c, and rho kappa_c must be a square in K for the tangent cells, so
        # rho is in kappa_0 K*^2 (kappa_0 = constant of the first tangent cell, up to squares) and the transversal
        # roots satisfy z_i^2 = kappa_0 f_i. (A model z_i^2 = f_i is a twist by kappa_0: same Jacobian, other points.)
        k0 = sqfree_class(kap[T[0]])
        g1, g2 = sp.expand(k0 * f1), sp.expand(k0 * f2)
        rec['kappa_0'] = k0
        rec['component_model_forms'] = [str(sp.factor(g1)), str(sp.factor(g2))]
        rec['model_over_Q'] = 'z1^2 = %s, z2^2 = %s over the conic (kappa_0 = %d times the restrictions)' % (
            sp.factor(g1), sp.factor(g2), k0)
        if genus == 1:
            F1 = sp.hessian(g1, (t, u)) / 2
            F2 = sp.hessian(g2, (t, u)) / 2
            g4 = sp.expand(lam * mu * (lam * F1 + mu * F2).det())
            rec['jacobian'] = jacobian_data(g4, grp)
        recs.append(rec)
    return recs


def main():
    fconics = five_tangent_conics()
    out = {'five_tangent_conics': len(fconics)}
    recs = []
    for name, A in sorted(CONFIGS.items()):
        if len(A) < 7:
            continue
        recs += line_records(A, name) + conic_records(A, name, fconics)
    out['records'] = recs
    with open(os.path.join(HERE, 'pencils.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print('five-tangent conics:', len(fconics))
    for r in recs:
        jac = r.get('jacobian', {})
        print(r['config'], r['construction'][:2], r['plane_image'], 'g=%s' % r.get('genus'),
              r.get('field_of_definition'), 'DEG' if r.get('degenerate') else 'nondeg',
              'cond', jac.get('conductor'), 'rankK', jac.get('rank_over_K_bounds'), r.get('note', ''))


if __name__ == '__main__':
    main()
