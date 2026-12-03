"""Shared helpers for the line and conic censuses: degeneracy, symmetry keys, and the
arithmetic follow-up (tower, points, ranks, sample boards) for one (curve, cell set)."""
import itertools
import sympy as sp

from lowdeg import (CELLS, SYMS, act, act_set, mask, complement, analyze, tower, board_check,
                    board_from_point, genus_one_data, eval_form, t, u, cell_values, canon)


def act_point(g, p):
    """Action of a board symmetry on (m, S, D) (signed permutation on (S, D))."""
    perm, sg = g
    SD = (p[1], p[2])
    return (p[0], sg[0] * SD[perm[0]], sg[1] * SD[perm[1]])


def act_line(g, L):
    """Lines a m + b S + c D = 0 transform like points (signed permutations are orthogonal)."""
    return act_point(g, L)


def degeneracy_of_curve(param):
    """Reasons why every point of the curve is a degenerate board (zero or repeated entry)."""
    L = cell_values(param)
    reasons = []
    for c in CELLS:
        if L[c] == 0:
            reasons.append('cell %s vanishes identically' % (c,))
    for c1, c2 in itertools.combinations(CELLS, 2):
        if sp.expand(L[c1] - L[c2]) == 0:
            reasons.append('cells %s and %s equal identically' % (c1, c2))
    return reasons


def follow_up(param, A, res, nsamples=12, height=200):
    """Arithmetic of a lift of genus <= 1 whose components are defined over Q."""
    out = {}
    if res['genus'] > 1 or not res['components_over_Q']:
        return out
    if res['r'] == 0:
        tw = {'kind': 'P1', 'param': (t, u), 'vars': (t, u), 'steps': []}
    else:
        tw = tower(res['_model_forms'])
    out['tower'] = tw['kind']
    out['tower_steps'] = tw.get('steps', [])
    samples = []
    if tw['kind'] == 'P1':
        X, Y = tw['param']
        a, b = tw['vars']
        seen = set()
        for p, q in [(p, q) for p in range(-4, 5) for q in range(1, 4)] + [(1, 0)]:
            if sp.gcd(p, q) != 1:
                continue
            tt = eval_form(X, p, q, a, b)
            uu = eval_form(Y, p, q, a, b)
            if tt == 0 and uu == 0:
                continue
            key = (tt / uu) if uu != 0 else 'inf'
            if key in seen:
                continue
            seen.add(key)
            bc = board_check(board_from_point(param, tt, uu), A)
            samples.append(bc)
            if len(samples) >= nsamples:
                break
    elif tw['kind'] == 'quartic':
        g1 = genus_one_data(tw['kappa'], tw['w'], tw['vars'], bound=height)
        out['genus_one'] = g1
        X, Y = tw['param']
        a, b = tw['vars']
        for pt in g1['points'][:nsamples]:
            xx = sp.Rational(pt[0])
            tt = eval_form(X, xx, 1, a, b)
            uu = eval_form(Y, xx, 1, a, b)
            if tt == 0 and uu == 0:
                continue
            samples.append(bc_with_x(param, A, tt, uu, pt))
        if g1.get('points_at_infinity'):
            tt = eval_form(X, 1, 0, a, b)
            uu = eval_form(Y, 1, 0, a, b)
            if not (tt == 0 and uu == 0):
                samples.append(bc_with_x(param, A, tt, uu, ['inf']))
    out['samples'] = samples
    good = [sm for sm in samples if sm.get('squares_ok') and sm['nonzero'] and sm['distinct']]
    out['nondegenerate_sample_found'] = bool(good)
    out['new_example_candidate'] = any(not sm.get('is_bremner') for sm in good)
    return out


def bc_with_x(param, A, tt, uu, pt):
    bc = board_check(board_from_point(param, tt, uu), A)
    bc['quartic_point'] = pt
    return bc


def public(res):
    """Strip private model fields for JSON output."""
    return {k: v for k, v in res.items() if not k.startswith('_')}
