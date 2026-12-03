"""Eigenspace decomposition of H^2 of the minimal resolution of X_A.

X_A: x_c^2 = l_c (c in A) is a G = (Z/2)^A / diagonal cover of P^2.  Blow up the
triple points of the arrangement {l_c = 0 : c in A} to get Yhat; the
normalised pull-back of X_A to Yhat is a smooth G-cover Xtilde of Yhat branched
along the simple normal crossing divisor
    D = sum_{c in A} L_c (inertia e_c) + sum_{p triple} E_p (inertia e_{T_p}),
and Xtilde is the minimal resolution of X_A (REPORT.md, Lemma E1).
Characters of G are the even subsets T of A.

Two independent computations of dim H^2(Xtilde, Q)_T for every T:
  (formula)   dim H^2_T = e(Yhat) - e(D_T)    (T nonempty),
              D_T = components whose inertia is odd on T  (REPORT.md, Prop. E2),
              which simplifies to 3 - 2|T| + C(|T|,2) + #0(T) - #3(T),
              #k(T) = number of triple points p of A with |T & T_p| = k;
  (Lefschetz) dim H^2_T = (1/|G|) sum_g chi_T(g) (e(Fix g) - 2),
              e(Fix g) from the fixed loci of the smooth abelian cover
              (stabiliser of a point = inertia group of its image).
Both need b1 = b3 = 0 (Xtilde is simply connected).

Also: the Hodge numbers per eigenspace (only |T| = 6 carries h^{2,0}, and it is
1 for each such T), b2, h^{1,1}, p_g for every configuration.

Run:  python eigenspaces.py   (< 1 s).  Writes eigenspaces.json.
"""
import json
import os
from itertools import combinations
from math import comb

from grid import HERE, TRIPLES, POINTS, bremner_label, load_configurations, setname


def even_subsets(A):
    A = sorted(A)
    out = []
    for k in range(0, len(A) + 1, 2):
        out += [frozenset(s) for s in combinations(A, k)]
    return out


def triple_points(A):
    return [t for t in TRIPLES if t <= A]


def components(A):
    """Branch components of Xtilde -> Yhat: (name, inertia as subset of A mod complement)."""
    comps = [(('L', c), frozenset([c])) for c in sorted(A)]
    comps += [(('E', tuple(sorted(t))), t) for t in triple_points(A)]
    return comps


def crossings(A):
    """Pairs of components of D that meet (each in exactly one point)."""
    trip = triple_points(A)
    out = []
    for a, b in combinations(sorted(A), 2):
        # strict transforms meet unless a, b lie on a common triple point of A
        if not any(a in t and b in t for t in trip):
            out.append((('L', a), ('L', b)))
    for t in trip:
        for c in sorted(t):
            out.append((('L', c), ('E', tuple(sorted(t)))))
    return out


def chi(T, U):
    """Value of the character T on the element e_U of G."""
    return -1 if len(T & U) % 2 else 1


def dim_formula(A, T):
    if not T:
        return 1 + len(triple_points(A))
    k = [len(T & t) for t in triple_points(A)]
    return 3 - 2 * len(T) + comb(len(T), 2) + k.count(0) - k.count(3)


def dim_euler(A, T):
    """e(Yhat) - e(D_T), computed from the components and crossings directly."""
    trip = triple_points(A)
    e_Yhat = 3 + len(trip)
    comps = dict(components(A))
    odd = {n for n, U in comps.items() if chi(T, U) == -1}
    nodes = sum(1 for x, y in crossings(A) if x in odd and y in odd)
    e_DT = 2 * len(odd) - nodes
    return e_Yhat - e_DT


def group_elements(A):
    """Representatives U of G = subsets of A modulo complement."""
    A = sorted(A)
    a0 = A[0]
    out = []
    for k in range(len(A) + 1):
        for s in combinations(A, k):
            if a0 not in s:
                out.append(frozenset(s))
    return out


def same(U, V, A):
    return U == V or U == A - V


def dim_lefschetz(A):
    A = frozenset(A)
    comps = components(A)
    cross = crossings(A)
    G = group_elements(A)
    n = len(G)
    inert = dict(comps)
    # number of crossing points on each component
    k = {name: 0 for name, _ in comps}
    for x, y in cross:
        k[x] += 1
        k[y] += 1
    # Euler number of Xtilde (check against c2 = 80 / 256 / 768)
    eD = 2 * len(comps) - len(cross)
    e_Yhat = 3 + len(triple_points(A))
    e_X = n * (e_Yhat - eD) + (n // 2) * (eD - len(cross)) + (n // 4) * len(cross)
    L = {}
    for g in G:
        if not g:
            L[g] = e_X
            continue
        e = 0
        for name, U in comps:
            if same(U, g, A):
                e += (n // 2) * 2 - (n // 4) * k[name]   # curve: 2*(n/2) - (n/4)*#crossings
        for x, y in cross:
            prod = inert[x] ^ inert[y]
            if same(prod, g, A):
                e += n // 4                               # isolated fixed points
        L[g] = e
    out = {}
    for T in even_subsets(A):
        s = sum(chi(T, g) * (L[g] - 2) for g in G)
        assert s % n == 0
        out[T] = s // n
    return out, e_X


def main():
    conf = load_configurations()
    result = {}
    for name in sorted(conf):
        A = conf[name]
        if len(A) < 7:
            continue
        lef, e_X = dim_lefschetz(A)
        rows = []
        b2 = 0
        for T in even_subsets(A):
            d1 = dim_formula(A, T)
            d2 = dim_euler(A, T) if T else d1
            d3 = lef[T]
            assert d1 == d2 == d3, (name, sorted(T), d1, d2, d3)
            b2 += d1
            rows.append(T)
        trip = triple_points(A)
        # summary by |T| and by the number of triple points inside T
        summary = {}
        for T in rows:
            n3 = sum(1 for t in trip if t <= T)
            n0 = sum(1 for t in trip if not (t & T))
            key = f"|T|={len(T)}"
            summary.setdefault(key, []).append(
                {'T': sorted(T), 'dim': dim_formula(A, T), 'triples_inside': n3,
                 'triples_disjoint': n0,
                 'K3_label': bremner_label(T) if len(T) == 6 else None})
        pg = comb(len(A), 6) * 1 + (comb(len(A), 8) * 3 if len(A) >= 8 else 0)
        result[name] = {'cells': sorted(A), 'triple_points': len(trip), 'euler_number': e_X,
                        'b2': b2, 'p_g': pg, 'h11': b2 - 2 * pg, 'eigenspaces': summary}
        six = [r for r in summary.get('|T|=6', [])]
        print(f"{name}: t3={len(trip)} e={e_X} b2={b2} p_g={pg} h11={b2 - 2 * pg}; "
              f"|T|=6 pieces: " + ' '.join(f"{r['K3_label']}(d={r['dim']})" for r in six))
        for key in sorted(summary):
            dims = [r['dim'] for r in summary[key]]
            print(f"    {key}: {len(dims)} characters, total dim {sum(dims)}, dims {sorted(dims)}")
    with open(os.path.join(HERE, 'eigenspaces.json'), 'w') as fh:
        json.dump(result, fh, indent=1)


if __name__ == '__main__':
    main()
