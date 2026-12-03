"""Relative square classes of the conics defined over quadratic fields (REPORT.md section 4.2, as
corrected after review; PART2.md section 5).

For each (conic over K = Q(sqrt d), cell set) record of census_conics_sage.json with a lift of genus
<= 1, compute the relation group N from the contact data (tangent cells, crossings on the conic),
evaluate every relation at a K-point of the conic off the cell lines (Lemma F over K), and decide
whether the relative constants are squares in K.  Records with trivial relative kappa have lifted
components defined over K itself: one-parameter families of boards with entries in K whose seven
kept entries are squares in K.  Orbits are taken under the joint action of the board symmetries on
the conic and the cell set, and Galois conjugation.

Run (Sage's Python): sage-python search/low-degree/quadratic_conics_relative.py
Writes search/low-degree/quadratic_conics_relative.json.
"""
import itertools
import json
import os

from sage.all import QQ, QuadraticField, matrix, vector

HERE = os.path.dirname(os.path.abspath(__file__))
SYMS = [((p0, p1), (s0, s1)) for (p0, p1) in ((0, 1), (1, 0)) for s0 in (1, -1) for s1 in (1, -1)]


def line(c):
    return vector(QQ, (1, c[0], c[1]))


def config_names():
    d = json.load(open(os.path.join(HERE, '..', '..', 'surfaces', 'invariants', 'configurations.json')))
    names = {}
    for c in d['configurations']:
        for orb in c['orbit']:
            names[tuple(sorted(tuple(x) for x in orb))] = c['name']
    return names


def masks(M, cells):
    dual = M.adjugate()
    tang = {c for c in cells if line(c) * dual * line(c) == 0}
    sec = [c for c in cells if c not in tang]
    mk = {c: set() for c in cells}
    for a, b in itertools.combinations(sec, 2):
        P = line(a).cross_product(line(b))
        if P * M * P == 0:
            key = tuple(P / next(x for x in P if x))
            mk[a].add(key)
            mk[b].add(key)
    for c in sec:
        k = 0
        while len(mk[c]) < 2:
            mk[c].add((c, k))
            k += 1
    return tang, mk


def relations(cells, mk):
    """Basis of N: even subsets with even multiplicity at every odd point."""
    pts = sorted({p for c in cells for p in mk[c]}, key=str)
    idx = {p: i for i, p in enumerate(pts)}
    vecs = []
    for c in cells:
        v = 1 << len(pts)                    # parity bit for even weight
        for p in mk[c]:
            v |= 1 << idx[p]
        vecs.append(v)
    basis, ker = {}, []
    for k, v in enumerate(vecs):
        comb = 1 << k
        while v:
            p = v.bit_length() - 1
            if p in basis:
                v ^= basis[p][0]
                comb ^= basis[p][1]
            else:
                basis[p] = (v, comb)
                break
        if v == 0:
            ker.append(comb)
    return ker


def point_on(M, cells):
    """A K-point of the conic off all cell lines (projection from a tangency point or any point)."""
    K = M.base_ring()
    dual = M.adjugate()
    starts = [dual * line(c) for c in cells if line(c) * dual * line(c) == 0]
    for P in starts:
        piv = next(i for i, x in enumerate(P) if x)
        dirs = [vector(K, [int(i == j) for j in range(3)]) for i in range(3) if i != piv]
        for n in range(60):
            R = dirs[0] + n * dirs[1]
            Q = (R * M * R) * P - 2 * (P * M * R) * R
            if any(Q) and Q * M * Q == 0 and all(line(c) * Q != 0 for c in cells):
                return Q
    raise RuntimeError('no point found')


def joint_key(d, entries, cells):
    K = QuadraticField(d, 'r')
    r = K.gen()
    M = matrix(K, 3, 3, [QQ(a) + QQ(b) * r for a, b in entries])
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
            cs = tuple(sorted((sg[0] * c[perm[0]], sg[1] * c[perm[1]]) for c in cells))
            keys.append((tuple(tuple(x.list()) for x in N.list()), cs))
    return min(keys)


def fmt(K, x):
    a, b = x.list()
    return '%s%s%s*sqrt(%d)' % (a, '+' if b >= 0 else '-', abs(b), K.discriminant() // 4 if K.discriminant() % 4 == 0 else K.discriminant()) if b else str(a)


def main():
    names = config_names()
    data = json.load(open(os.path.join(HERE, 'census_conics_sage.json')))
    out, seen = [], {}
    for rec in data['records']:
        if rec['conic_field_degree'] != 2:
            continue
        d = rec['sqrt_d']
        K = QuadraticField(d, 'r')
        r = K.gen()
        M = matrix(K, 3, 3, [QQ(a) + QQ(b) * r for a, b in rec['matrix_exact']])
        cells = [tuple(c) for c in rec['cells']]
        tang, mk = masks(M, cells)
        ker = relations(cells, mk)
        P = point_on(M, cells)
        nonsq = []
        for comb in ker:
            val = 1
            for k, c in enumerate(cells):
                if comb >> k & 1:
                    val *= line(c) * P
            if not K(val).is_square():
                nonsq.append([list(c) for k, c in enumerate(cells) if comb >> k & 1])
        key = joint_key(d, rec['matrix_exact'], cells)
        trivial = not nonsq
        row = {'k': rec['k'], 'config': names[tuple(sorted(cells))], 'd': d, 'cells': rec['cells'], 'r': rec['r'],
               'genus': rec['genus'], 'B': rec['B'], 'relative_kappa_trivial': trivial,
               'nonsquare_relations': nonsq[:3], 'matrix_exact': rec['matrix_exact'],
               'tangent_cells': rec['tangent_cells'], 'point': [str(x) for x in P]}
        out.append(row)
        seen.setdefault(key, row)
    orbits = list(seen.values())
    with open(os.path.join(HERE, 'quadratic_conics_relative.json'), 'w') as fh:
        json.dump({'raw_records': out, 'joint_orbits': orbits}, fh, indent=1, default=str)
    from collections import Counter
    print('raw:', Counter((r['k'], r['relative_kappa_trivial']) for r in out))
    print('joint orbits:', Counter((r['k'], r['relative_kappa_trivial']) for r in orbits))
    for r in orbits:
        print(r['k'], r['config'], 'd=%d' % r['d'], 'trivial' if r['relative_kappa_trivial'] else 'nontrivial',
              r['cells'], 'tangent', r['tangent_cells'])


if __name__ == '__main__':
    main()
