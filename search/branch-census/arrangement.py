"""Combinatorics of the cell lines used by the branch-pattern census.

Plane of magic squares: (m : S : D).  Cell c = (i, j), i, j in {-1, 0, 1}, carries the
linear form l_c = m + i*S + j*D (layout of the repository README).  Cells are indexed n = 3*(i+1) + (j+1),
the order of `cells_order` in surfaces/invariants/configurations.json.

Everything is exact (integers, Fractions).  This module has no third-party imports.
"""
from fractions import Fraction
from itertools import combinations
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
INDEX = {c: n for n, c in enumerate(CELLS)}


def form(c):
    i, j = c
    return (1, i, j)


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def det3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def primitive(v):
    from math import gcd
    g = 0
    for x in v:
        g = gcd(g, abs(int(x)))
    w = [int(x) // g for x in v]
    for x in w:
        if x:
            if x < 0:
                w = [-y for y in w]
            break
    return tuple(w)


def crossing_points(cells):
    """Map plane point (primitive integer vector) -> frozenset of cells of `cells` through it,
    for every point where at least two of the given cell lines meet."""
    pts = {}
    for a, b in combinations(sorted(cells), 2):
        p = primitive(cross(form(a), form(b)))
        pts.setdefault(p, set()).update((a, b))
    return {p: frozenset(s) for p, s in pts.items()}


# ---------------------------------------------------------------------------
# board group: signed permutations of (i, j)

def board_group():
    """List of 8 maps g on cells, each given as a dict cell -> cell, together with the
    induced map on plane points: l_{g(c)}(g.P) = l_c(P)."""
    out = []
    for swap in (False, True):
        for s1 in (1, -1):
            for s2 in (1, -1):
                def cmap(c, swap=swap, s1=s1, s2=s2):
                    i, j = c
                    x, y = (j, i) if swap else (i, j)
                    return (s1 * x, s2 * y)

                def pmap(P, swap=swap, s1=s1, s2=s2):
                    # need m + s1*x*S' + s2*y*D' = m + i*S + j*D with (x,y) the image coords
                    m, S, D = P
                    if not swap:      # (i,j)->(s1 i, s2 j): S' = s1 S, D' = s2 D
                        return (m, s1 * S, s2 * D)
                    # (i,j)->(s1 j, s2 i): s1 j S' + s2 i D' = i S + j D: S' = s1 D, D' = s2 S
                    return (m, s1 * D, s2 * S)
                out.append(({c: cmap(c) for c in CELLS}, pmap))
    return out


GROUP = board_group()


def stabiliser(A):
    A = frozenset(A)
    return [(g, p) for g, p in GROUP if frozenset(g[c] for c in A) == A]


def check_group():
    for g, p in GROUP:
        for c in CELLS:
            for P in ((1, 2, 5), (3, -7, 11)):
                Q = p(P)
                lc = sum(x * y for x, y in zip(form(c), P))
                lg = sum(x * y for x, y in zip(form(g[c]), Q))
                assert lc == lg
    return True


# ---------------------------------------------------------------------------
# configurations

def orbit_reps(k):
    """Orbit representatives of k-subsets of cells under the board group; the representative
    is the orbit element whose released set (sorted indices) is lexicographically smallest."""
    seen = set()
    reps = []
    for A in combinations(CELLS, k):
        A = frozenset(A)
        if A in seen:
            continue
        orbit = {frozenset(g[c] for c in A) for g, _ in GROUP}
        seen |= orbit
        rep = min(orbit, key=lambda B: sorted(INDEX[c] for c in CELLS if c not in B))
        reps.append((rep, len(orbit)))
    return reps


def configuration_names():
    """cell set (frozenset) -> canonical name from surfaces/invariants/configurations.json,
    for every element of every named orbit."""
    names = {}
    data = None
    # the repository copy, or a copy next to this file (self-contained job directories)
    for path in (os.path.join(REPO, 'surfaces', 'invariants', 'configurations.json'),
                 os.path.join(HERE, 'configurations.json')):
        try:
            with open(path) as fh:
                data = json.load(fh)
            break
        except OSError:
            continue
    if data is None:
        raise FileNotFoundError('configurations.json (surfaces/invariants) not found')
    for conf in data['configurations']:
        for cells in conf['orbit']:
            names[frozenset(tuple(c) for c in cells)] = conf['name']
    return names


NAMES = configuration_names()


def name_of(A):
    return NAMES.get(frozenset(A), 'k%d' % len(A))


def cells_key(A):
    """Stable key of a cell set: the sorted list of [i, j]."""
    return [list(c) for c in sorted(A)]


# ---------------------------------------------------------------------------
# linear relations among the kept cell forms

def _nullspace(rows, n):
    """Rational nullspace of a list of rows (length n)."""
    M = [[Fraction(x) for x in r] for r in rows]
    piv = []
    r = 0
    for col in range(n):
        p = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][col]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(col)
        r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -M[i][f]
        basis.append(v)
    return basis


def _rank(vectors):
    """Rank of a list of rational vectors."""
    if not vectors:
        return 0
    n = len(vectors[0])
    return n - len(_nullspace(vectors, n))


def relation_basis(A):
    """A basis of {r in Q^A : sum r_c l_c = 0} made of relations of minimal support:
    three-term relations of concurrent kept triples first, then four-term ones.
    Returned as list of dicts cell -> integer coefficient."""
    A = sorted(A)
    chosen = []
    for size in (3, 4):
        for sub in combinations(A, size):
            cols = [form(c) for c in sub]
            # relations supported on sub: nullspace of the 3 x size matrix
            ns = _nullspace([[cols[k][row] for k in range(size)] for row in range(3)], size)
            if len(ns) != 1 or any(x == 0 for x in ns[0]):
                continue
            v = ns[0]
            from math import lcm
            den = 1
            for x in v:
                den = lcm(den, x.denominator)
            rel = {c: int(x * den) for c, x in zip(sub, v)}
            cand = chosen + [rel]
            vecs = [[r.get(c, 0) for c in A] for r in cand]
            if _rank(vecs) == len(cand):
                chosen.append(rel)
            if len(chosen) == len(A) - 3:
                return chosen
    assert len(chosen) == len(A) - 3
    return chosen


if __name__ == '__main__':
    check_group()
    for k in (6, 7, 8, 9):
        reps = orbit_reps(k)
        print(k, len(reps), sum(s for _, s in reps))
        if k >= 7:
            for A, s in reps:
                print('  ', name_of(A), s, sorted(set(CELLS) - A), relation_basis(A))
