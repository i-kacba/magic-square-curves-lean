"""Solutions of a non-empty census system: from the saturated ideal to explicit plane curves.

Run with Sage's Python:   sage-python -B extract.py RECORDS.jsonl [--out OUT.jsonl]

Each input record (written by run_degree.py --formulation plane --extract) carries the cell set,
degree, masks, and the generators of the saturated ideal I in the variables
(T, l, m_k, S_k, D_k, a_*).  For every minimal associated prime of I:
  * projective dimension = Krull dimension - 1 (the scale is not fixed);
  * for projective dimension 0: fix the scale by a coefficient that does not vanish on the
    prime, eliminate the a-variables, and compute the points over Qbar; each point is an
    explicit map t -> (m : S : D) over a number field;
  * reduce the map (common factors = base points; the image degree tells whether the map is
    birational onto a curve of degree d), compute the implicit plane equation and whether it is
    defined over Q (after scaling), and group the points into plane curves.
Positive-dimensional primes are reported with their dimension and a sample of generators; they
are analysed separately (REPORT.md).
"""
import json
import sys

from sage.all import (QQ, QQbar, PolynomialRing, ideal, gcd, lcm, matrix, vector,
                      number_field_elements_from_algebraics, Integer, factor)

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def build(rec):
    names = rec['vars']
    R = PolynomialRing(QQ, names, order='degrevlex')
    gens = [R(g) for g in rec['gens']]
    return R, ideal(gens)


def map_from_point(R, d, pt):
    """pt: dict var-name -> algebraic number.  Returns (K, m, S, D, l) with polynomials over K."""
    names = ['m%d' % k for k in range(d + 1)] + ['S%d' % k for k in range(d + 1)] + \
            ['D%d' % k for k in range(d + 1)]
    vals = [pt[n] for n in names]
    if 'l' in pt:
        vals.append(pt['l'])
    K, elts, emb = number_field_elements_from_algebraics(vals, minimal=True)
    Kt = PolynomialRing(K, 't')
    t = Kt.gen()
    m = sum(elts[k] * t ** k for k in range(d + 1))
    S = sum(elts[d + 1 + k] * t ** k for k in range(d + 1))
    D = sum(elts[2 * d + 2 + k] * t ** k for k in range(d + 1))
    lam = elts[3 * d + 3] if 'l' in pt else None
    return K, m, S, D, lam


def implicit(K, m, S, D, d):
    """Kernel of K[x,y,z]_e -> K[t] for the smallest e <= d with a nonzero kernel;
    returns (e, form) with form a polynomial over K in (m, S, D)."""
    P = PolynomialRing(K, ['m', 'S', 'D'])
    x, y, z = P.gens()
    Kt = m.parent()
    for e in range(1, d + 1):
        mons = [x ** a * y ** b * z ** (e - a - b) for a in range(e + 1) for b in range(e + 1 - a)]
        # homogenise: the map is (m, S, D) as binary forms of degree d (dehomogenised)
        cols = []
        for mon in mons:
            ex = mon.exponents()[0]
            cols.append(m ** ex[0] * S ** ex[1] * D ** ex[2])
        N = e * d
        M = matrix(K, [[c[k] for c in cols] for k in range(N + 1)])
        ker = M.right_kernel()
        if ker.dimension() > 0:
            v = ker.basis()[0]
            return e, sum(v[i] * mons[i] for i in range(len(mons)))
    return None, None


def rational_form(F):
    """If F is a K-multiple of a polynomial over Q, return that primitive integer polynomial."""
    coeffs = F.coefficients()
    lead = coeffs[0]
    G = F / lead
    try:
        P = PolynomialRing(QQ, ['m', 'S', 'D'])
        H = P({e: QQ(c) for e, c in G.dict().items()})
    except (TypeError, ValueError):
        return None
    den = lcm([c.denominator() for c in H.coefficients()])
    H = H * den
    g = gcd([c.numerator() for c in H.coefficients()])
    return H / g


def basepoint_family(R, P, d):
    """True if the generic point of the prime P is a map whose coordinates have a common zero
    (a finite one, or at t = oo): such a component consists of curves of lower degree."""
    names = [str(v) for v in R.gens()]
    Rz = PolynomialRing(QQ, names + ['zz'], order='degrevlex')
    z = Rz('zz')
    Pz = ideal([Rz(str(g)) for g in P.gens()])
    dim0 = Pz.dimension()
    co = lambda name: sum(Rz('%s%d' % (name, k)) * z ** k for k in range(d + 1))
    J = Pz + ideal([co('m'), co('S'), co('D')])
    finite = (J.dimension() == dim0 - 1)      # Pz has the free variable zz: dim0 = dim P + 1
    inf = all(P.reduce(R('%s%d' % (n, d))) == 0 for n in 'mSD')
    return bool(finite or inf)


def curve_properties(sample, maps, d, cells):
    """Degeneracy and lift data (lift.py) of the sample map, for its own cell set and for every
    cell set of size >= 6 on which its lift has genus <= 1."""
    from itertools import combinations
    from sage.all import QQ, PolynomialRing, NumberField
    import lift
    m, S, D = maps
    out = {}
    forms = lift.cell_forms(m, S, D)
    zero = [list(c) for c in CELLS if forms[c] == 0]
    equal = [[list(a), list(b)] for a, b in combinations(CELLS, 2) if forms[a] == forms[b]]
    out['zero_cells'] = zero
    out['equal_cells'] = equal
    if sample['image_degree'] != d or sample['base_point_degree'] != 0:
        out['nonbirational_or_basepoints'] = True
        return out
    A = [tuple(c) for c in cells]
    try:
        out['lift'] = lift.lift_data(m, S, D, d, A)
    except ValueError as exc:
        out['lift'] = {'error': str(exc)}
    low = []
    for k in (6, 7, 8, 9):
        for B in combinations(CELLS, k):
            if any(forms[c] == 0 for c in B):
                continue
            ld = lift.lift_data(m, S, D, d, B)
            if ld['genus'] in (0, 1):
                low.append({'cells': [list(c) for c in B], 'genus': ld['genus'], 'r': ld['r'],
                            'B': ld['B'], 'kappa': ld.get('kappa')})
    out['low_genus_cell_sets'] = low
    return out


def analyse_record(rec, max_points=64):
    R, I = build(rec)
    d = rec['degree']
    names = rec['vars']
    out = {'config': rec.get('config'), 'cells': rec['cells'], 'degree': d, 'pattern': rec['pattern'],
           'masks': rec['masks'], 'components': []}
    primes = I.minimal_associated_primes()
    avars = [R(n) for n in names if n[0] in 'au' or n == 'T']
    fixed = bool(rec.get('scale_fixed'))
    coefvars = [R(n) for n in names if n[0] in 'mSD']
    # residual PGL_2: removed by the charts of systems.charts when present
    group_dim = 0 if rec.get('chart') else {0: 3, 2: 1, 3: 0, 4: 0}[rec['b']]
    for P in primes:
        comp = {'krull_dim': int(P.dimension())}
        comp['proj_dim'] = comp['krull_dim'] - (0 if fixed else 1)
        comp['family_dim'] = comp['proj_dim'] - group_dim
        if comp['family_dim'] != 0 or (rec['b'] == 0 and not rec.get('chart')):
            comp['gens_sample'] = [str(g) for g in P.gens()[:12]]
            comp['basepoint_family'] = basepoint_family(R, P, d)
            out['components'].append(comp)
            continue
        # fix the scale (unless fixed by the system) and, for b = 2, the torus t -> rho t:
        # coefficient x_k of t^k scales by mu * rho^k; setting two non-vanishing coefficients
        # with different k (or one with k != d when the scale is fixed at t = oo) to 1 leaves a
        # finite group.
        J = P
        used_k = [d] if fixed else []
        need = (0 if fixed else 1) + group_dim
        for v in coefvars:
            if need == 0:
                break
            k = int(str(v)[1:])
            if P.reduce(v) == 0 or (rec['b'] == 2 and not rec.get('chart') and k in used_k):
                continue
            J = J + ideal([v - 1])
            used_k.append(k)
            need -= 1
        comp['normalised_by'] = [str(x) for x in used_k]
        Je = J.elimination_ideal(avars) if avars else J
        keep = [n for n in names if not (n[0] in 'au' or n == 'T')]
        R2 = PolynomialRing(QQ, keep, order='degrevlex')
        Je = ideal([R2(str(g)) for g in Je.gens()])
        if Je.dimension() != 0:
            comp['error'] = 'normalised ideal not zero-dimensional'
            out['components'].append(comp)
            continue
        pts = Je.variety(QQbar)
        comp['points'] = len(pts)
        curves = {}
        for pt in pts[:max_points]:
            ptd = {str(k): val for k, val in pt.items()}
            K, m, S, D, lam = map_from_point(R, d, ptd)
            g = gcd([m, S, D])
            e, F = implicit(K, m, S, D, d)
            key = None
            Fq = rational_form(F) if F is not None else None
            rec_pt = {'field_degree': int(K.degree()),
                      'field': str(K.defining_polynomial()) if K.degree() > 1 else 'QQ',
                      'base_point_degree': int(g.degree()),
                      'image_degree': None if e is None else int(e),
                      'map': [str(m), str(S), str(D)],
                      'l': None if lam is None else str(lam)}
            if Fq is not None:
                rec_pt['equation_over_Q'] = str(Fq)
                key = str(Fq)
            else:
                rec_pt['equation'] = str(F)
                key = 'K:' + str(F)
            curves.setdefault(key, []).append((rec_pt, (m, S, D)))
        comp['curves'] = []
        for k, v in curves.items():
            entry = {'key': k, 'points': len(v), 'sample': v[0][0]}
            entry.update(curve_properties(v[0][0], v[0][1], d, rec['cells']))
            comp['curves'].append(entry)
        out['components'].append(comp)
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('records')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    fh = open(args.out, 'a') if args.out else sys.stdout
    for line in open(args.records):
        rec = json.loads(line)
        if rec.get('result') != 'nonempty' or 'gens' not in rec:
            continue
        res = analyse_record(rec)
        fh.write(json.dumps(res) + '\n')
        fh.flush()


if __name__ == '__main__':
    main()
