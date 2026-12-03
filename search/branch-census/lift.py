"""Lift data of a rational plane curve to the covers X_A (Theorem C1 of search/low-degree, restated
as BC1 in REPORT.md), computed independently of that track's code.

Input: a parametrisation t -> (m(t) : S(t) : D(t)) by polynomials over a number field K (or Q),
viewed as binary forms of degree d (the order at t = oo is d - deg).  For a cell set A:
  places   = irreducible factors over K of the cell forms, plus oo; a place of degree w stands for
             w geometric points with the same parity vector;
  B        = number of geometric points where some F_c (c in A) has odd order;
  r        = F_2-rank of the parity vectors of the ratios F_c / F_c0;
  genus    = 0 if r = 0, else 1 + 2^(r-2) (B - 4)   (rational normalisation);
  kappa    = for K = Q: the square classes of the constants of the even products (field of
             definition of the components, Proposition C2 of search/low-degree).
Run with Sage's Python.
"""
from itertools import combinations

from sage.all import QQ, ZZ, GF, matrix, vector, PolynomialRing, prod

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def cell_forms(m, S, D):
    return {c: m + c[0] * S + c[1] * D for c in CELLS}


def parity_vectors(forms, d, A):
    """Return (places, vectors): places = list of (key, weight); vectors[c] = tuple of parities."""
    A = sorted(A)
    facs = {}
    keys = []
    weights = {}
    orders = {c: {} for c in A}
    for c in A:
        F = forms[c]
        if F == 0:
            raise ValueError('cell %s vanishes identically' % (c,))
        inf = d - F.degree()
        if inf:
            orders[c]['oo'] = inf
        for p, e in F.factor():
            key = str(p.monic())
            if key not in weights:
                weights[key] = p.degree()
                keys.append(key)
            orders[c][key] = orders[c].get(key, 0) + e
    if any('oo' in orders[c] for c in A):
        keys.append('oo')
        weights['oo'] = 1
    vec = {c: tuple(orders[c].get(k, 0) % 2 for k in keys) for c in A}
    return [(k, weights[k]) for k in keys], vec


def lift_data(m, S, D, d, A):
    forms = cell_forms(m, S, D)
    A = sorted(A)
    places, vec = parity_vectors(forms, d, A)
    c0 = A[0]
    rows = [[(a - b) % 2 for a, b in zip(vec[c], vec[c0])] for c in A[1:]]
    r = matrix(GF(2), rows).rank() if rows and rows[0] else 0
    branch = [(k, w) for idx, (k, w) in enumerate(places)
              if len({vec[c][idx] for c in A}) > 1]
    B = sum(w for _, w in branch)
    genus = 0 if r == 0 else 1 + 2 ** (r - 2) * (B - 4)
    out = {'r': int(r), 'B': int(B), 'genus': int(genus) if genus == int(genus) else str(genus),
           'branch_places': [k for k, _ in branch]}
    K = m.parent().base_ring()
    if K is QQ:
        out['kappa'] = kappa_classes(forms, vec, A)
    return out


def squarefree_class(q):
    q = QQ(q)
    n = q.numerator() * q.denominator()
    return int(ZZ(n).squarefree_part())


def kappa_classes(forms, vec, A):
    """Generators of the group of square classes kappa_n over the even relations n: subsets of A
    of even size with sum of parity vectors zero.  Returns the list of distinct classes != 1
    (as squarefree integers) of a basis of the relation space, and the subgroup they generate."""
    A = sorted(A)
    n = len(A)
    M = matrix(GF(2), [list(vec[c]) + [1] for c in A])   # last column: parity of |n|
    ker = M.left_kernel()
    classes = []
    for v in ker.basis():
        sel = [A[i] for i in range(n) if v[i]]
        G = prod(forms[c] for c in sel)
        # G = lc * (monic square); the constant's square class
        classes.append(squarefree_class(G.leading_coefficient()))
    group = {1}
    for k in classes:
        group |= {squarefree_class(g * k) for g in group}
    return {'basis_classes': classes, 'group': sorted(group)}
