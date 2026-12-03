"""Validation of the census code (REPORT.md §3).

    python validate.py            (needs SINGULAR; about two minutes)

1. Nine cells, pattern counts for degrees 3, 4, 5: must equal the heights attack's counts
   (root_branch_masks.out: parity 148 / 2645 / 148, admissible 128 / 2297 / 144, orbits by number of
   branch places {4: 26, 3: 1}, {4: 329, 3: 30, 2: 14, 0: 1}, {4: 30, 3: 1}).
2. Nine cells, systems of degrees 1, 2, 3: only one pattern is non-empty (degree 1, the three row
   triples: the line D = 0 and its images), all others are unit ideals.
3. Six cells of rows 0 and 1, degree 4, the pattern of three pair masks at the row-1 triple point:
   non-empty, and the rational relation quartic 012 of prior/heights/REPORT.md §4.3 item 4,
   (m:S:D) = ((x^2+1)^2 : 3x^4 - 6x^2 - 1 : 4x(x^2-1)), moved to the normalised positions by
   x = t/(2 - t), satisfies every generator of the saturated ideal.
"""
from collections import Counter
import sys

import sympy as sp

from arrangement import orbit_reps, name_of
from patterns import enumerate_patterns, decode, canonical
from arrangement import stabiliser
from systems import solve

EXPECTED = {3: (148, 128, {4: 26, 3: 1}), 4: (2645, 2297, {4: 329, 3: 30, 2: 14, 0: 1}),
            5: (148, 144, {4: 30, 3: 1})}


def nine():
    (A, _), = orbit_reps(9)
    return A


def check_counts():
    A = nine()
    ok = True
    for d, (par, adm, orb) in EXPECTED.items():
        counts, reps = enumerate_patterns(A, d)
        p = sum(v for (s, b), v in counts.items() if s == 'parity')
        a = sum(v for (s, b), v in counts.items() if s == 'admissible')
        o = dict(Counter(len(r) for r in reps))
        good = (p, a, o) == (par, adm, orb)
        ok &= good
        print('nine cells, degree %d: parity %d admissible %d orbits %s  %s' % (d, p, a, o, 'OK' if good else 'MISMATCH'))
    return ok


def check_nine_systems():
    A = nine()
    ok = True
    for d in (1, 2, 3):
        counts, reps = enumerate_patterns(A, d)
        res = Counter()
        for key in reps:
            r, S, out = solve(A, d, [decode(c) for c in key], timeout=120, formulation='plane',
                              strategy='pin')
            if r['status'] != 'ok':
                r, S, out = solve(A, d, [decode(c) for c in key], timeout=300, formulation='plane',
                                  strategy='seq')
            res[r.get('result', r['status'])] += 1
        want = {'nonempty': 1, 'unit': 1} if d == 1 else {'unit': len(reps)}
        good = dict(res) == want
        ok &= good
        print('nine cells, degree %d systems: %s  %s' % (d, dict(res), 'OK' if good else 'MISMATCH'))
    return ok


def check_012():
    A = frozenset([(0, -1), (0, 0), (0, 1), (1, -1), (1, 0), (1, 1)])
    masks = [frozenset([(1, -1), (1, 0)]), frozenset([(1, -1), (1, 1)]), frozenset([(1, 0), (1, 1)])]
    r, S, out = solve(A, 4, masks, timeout=600, formulation='plane', strategy='seq', extract=True)
    if r.get('result') != 'nonempty':
        print('six cells, 012 pattern:', r, 'MISMATCH')
        return False
    # positions: S.masks order is oo, 0, 1
    pos = {S.masks[0]: 'oo', S.masks[1]: '0', S.masks[2]: '1'}
    x, t = sp.symbols('x t')
    m = (x**2 + 1)**2
    Sx = 3 * x**4 - 6 * x**2 - 1
    Dx = 4 * x * (x**2 - 1)
    # the masks of 012 sit at x = -1 {(1,-1),(1,0)}, x = 0 {(1,-1),(1,1)}, x = 1 {(1,0),(1,1)}
    assert pos[masks[0]] == 'oo' and pos[masks[1]] == '0' and pos[masks[2]] == '1'
    sub = {x: t / (2 - t)}
    forms = [sp.Poly(sp.cancel(f.subs(sub) * (2 - t)**4), t) for f in (m, Sx, Dx)]
    vals = {}
    for name, F in zip('mSD', forms):
        for k in range(5):
            vals[sp.Symbol('%s%d' % (name, k))] = F.coeff_monomial(t**k)
    syms = {v: sp.Symbol(v) for v in r['vars']}
    gens = [sp.sympify(g.replace('^', '**'), locals=syms) for g in r['gens']]
    # the remaining unknowns (T, a_*) are existential: check after eliminating them by substitution
    # of the forced values: T from the Rabinowitsch-free 'seq' run is 0; a_* are square roots, so
    # test the generators that involve only m, S, D coefficients and check the rest is consistent.
    only_msd = [g.subs(vals) for g in gens if all(str(s)[0] in 'mSD' for s in g.free_symbols)]
    good = all(sp.simplify(v) == 0 for v in only_msd)
    rest = [sp.expand(g.subs(vals)) for g in gens if not all(str(s)[0] in 'mSD' for s in g.free_symbols)]
    free = set().union(*[g.free_symbols for g in rest]) if rest else set()
    sol = sp.solve([g for g in rest if g != 0], list(free), dict=True) if rest else [{}]
    good &= bool(sol)
    print('six cells, 012 pattern: non-empty; 012 satisfies the %d generators in (m,S,D) and the '
          'remaining %d are solvable: %s' % (len(only_msd), len(rest), 'OK' if good else 'MISMATCH'))
    return good


if __name__ == '__main__':
    ok = check_counts()
    ok &= check_nine_systems()
    ok &= check_012()
    print('ALL OK' if ok else 'FAILURES')
    sys.exit(0 if ok else 1)
