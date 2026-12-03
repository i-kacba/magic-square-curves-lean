"""Points and ranks of the genus-one lifts of the two quadratic-field conics whose relative square
classes are trivial (REPORT.md 4.2: 7e over Q(sqrt 2), 7b over Q(i); PART2.md section 5).

For each: parametrise the conic over K from a K-point, restrict the seven cell forms, take the
genus-one quotient y^2 = q(s) of the lift (a product of cells with odd support of size four),
compute its Jacobian E over K from the invariants I, J of q, bound the rank of E(K) by 2-descent
(Sage, Simon's algorithm), and search small points s in K at which all seven cells lie in one
K^*-square class (K-points of the lifted components).

Run (Sage's Python): sage-python search/low-degree/quadratic_conic_ranks.py
Writes search/low-degree/quadratic_conic_ranks.json.
"""
import itertools
import json
import os

from sage.all import QQ, QuadraticField, PolynomialRing, matrix, vector, EllipticCurve

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def main():
    data = json.load(open(os.path.join(HERE, 'quadratic_conics_relative.json')))
    out = []
    for rec in data['joint_orbits']:
        if not rec['relative_kappa_trivial']:
            continue
        d = rec['d']
        K = QuadraticField(d, 'r')
        r = K.gen()
        M = matrix(K, 3, 3, [QQ(a) + QQ(b) * r for a, b in rec['matrix_exact']])
        P = vector(K, [K(x) for x in rec['point']])
        R2 = PolynomialRing(K, 's,v')
        s, v = R2.gens()
        piv = next(i for i, x in enumerate(P) if x)
        idx = [i for i in range(3) if i != piv]
        V = vector(R2, [0, 0, 0])
        V[idx[0]] = s
        V[idx[1]] = v
        Mr = M.change_ring(R2)
        Pr = P.change_ring(R2)
        X = (V * Mr * V) * Pr - 2 * (Pr * Mr * V) * V
        A = [tuple(c) for c in rec['cells']]
        L = {c: X[0] + c[0] * X[1] + c[1] * X[2] for c in CELLS}
        # a product of cells whose squarefree part has degree 4
        quart = None
        for k in range(2, 8, 2):
            for n in itertools.combinations(A, k):
                F = 1
                for c in n:
                    F *= L[c]
                fac = F.factor()
                w = fac.unit()
                odd = 1
                for f, e in fac:
                    if e % 2:
                        odd *= f
                if odd.total_degree() == 4:
                    quart = (n, w * odd)
                    break
            if quart:
                break
        n, q = quart
        Rx = PolynomialRing(K, 'x')
        x = Rx.gen()
        qx = q(x, 1)
        coeffs = [qx[i] for i in range(4, -1, -1)]
        a, b, c, dd, e = coeffs
        I = 12 * a * e - 3 * b * dd + c * c
        J = 72 * a * c * e + 9 * b * c * dd - 27 * a * dd * dd - 27 * e * b * b - 2 * c ** 3
        E = EllipticCurve(K, [0, 0, 0, -27 * I, -27 * J]).global_minimal_model() if K.class_number() == 1 else EllipticCurve(K, [0, 0, 0, -27 * I, -27 * J])
        row = {'config': rec['config'], 'd': d, 'cells': rec['cells'], 'quotient_cells': [list(c) for c in n],
               'quartic': str(qx), 'E_ainvs': [str(t) for t in E.ainvs()], 'j': str(E.j_invariant()),
               'j_rational': E.j_invariant() in QQ}
        try:
            lo, hi, gens = E.simon_two_descent(lim1=3, lim3=30, limtriv=3)
            row['rank_bounds_over_K'] = [int(lo), int(hi)]
            row['generators_found'] = [str(g) for g in gens]
        except Exception as exc:
            row['rank_bounds_over_K'] = None
            row['rank_error'] = str(exc)[:200]
        # K-points of the lifted components: s in K small, all seven cells in one K^*-square class
        pts = []
        for a1, a2, den in itertools.product(range(-6, 7), range(-6, 7), range(1, 4)):
            t0 = (K(a1) + K(a2) * r) / den
            vals = {c: L[c](t0, 1) for c in CELLS}
            Av = [vals[c] for c in A]
            if any(z == 0 for z in Av):
                continue
            if all((z / Av[0]).is_square() for z in Av):
                pts.append({'s': str(t0), 'mSD': [str(X[i](t0, 1)) for i in range(3)],
                            'distinct': len(set(vals.values())) == 9})
        row['K_points'] = pts[:10]
        row['n_K_points'] = len(pts)
        out.append(row)
        print(row['config'], 'over Q(sqrt %d)' % d, 'j', row['j'], 'rank bounds', row.get('rank_bounds_over_K'),
              'K-points', len(pts), 'distinct', sum(p['distinct'] for p in pts), flush=True)
    with open(os.path.join(HERE, 'quadratic_conic_ranks.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
