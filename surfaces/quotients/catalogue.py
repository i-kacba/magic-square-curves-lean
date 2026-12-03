"""Catalogue of the quotients of the seven-square surfaces X_A.

X_A : x_c^2 = l_c (c in A, |A| = 7) is a (Z/2)^6-cover of P^2.  Its quotients
correspond to subspaces W of the space E_A of even subsets of A (the character
group): Y_W is the cover obtained by adjoining sqrt(prod_{c in T} l_c / L^|T|)
for T in W.  Y_W depends only on W (a set of subsets of the nine cells), so we
catalogue all subspaces W of E_9 whose support (union of members) has at most
seven cells, up to the dihedral group of the board, and record for every
seven-cell set A which of them are quotients of X_A.

Invariants of the normal surface Y_W (r = dim W, n = |support|):
  * singularities, from the local analysis at the crossing points (see REPORT.md,
    Lemma 1): over a crossing point p with lines L_p, let W_p be the image of W
    under T -> T & L_p and d = dim W_p; there are 2^(r-d) points above p and
    each has the type
        d = 1, W_p = <T0>: |T0| = 1 smooth, |T0| = 2 A1, |T0| = 3 D4;
        d = 2 (triple point), W_p = {T : |T & U| even}: |U| = 1 smooth,
              |U| = 2 A3, |U| = 3 the cyclic quotient 1/4(1,1) ("Q4");
        d = 2 (double point) smooth;  d = 3: A1.
  * chi(O) = sum_{T in W} (|T|/2 - 1)(|T|/2 - 2)/2, p_g = sum_{T} C(|T|/2 - 1, 2)
    (only |T| >= 6 contributes), q = 0  (Pardini: pi_* O = sum L_T^{-1},
    L_T = O(|T|/2)); all singularities are quotient singularities, hence
    rational, so these are the invariants of the minimal resolution.
  * K_Y = pi^*((n/2 - 3) H), K_Y^2 = 2^r (n/2 - 3)^2; on the minimal resolution
    K^2 = K_Y^2 - #Q4 (discrepancy -1/2 on the (-4)-curve).
  * topological Euler number of Y by stratification, then of the resolution
    (+1 per A1, +3 per A3, +4 per D4, +1 per Q4); Noether's formula
    12 chi = K^2 + e is checked for every W (independent check of the local
    analysis).

Run:  python catalogue.py  (about a minute).  Writes catalogue.json and
catalogue.txt next to this file.
"""
import json
import os
from collections import Counter, defaultdict
from itertools import combinations

from arrangement import (D4, DOUBLE, FULL, POINTS, TRIPLE, act, bits, board_picture,
                         canon_set, cellname, det3, popcount, setname)

HERE = os.path.dirname(os.path.abspath(__file__))

# Bremner's labels I..XVI of the six-square configurations (Acta Arith. 99, 2001,
# p. 290), given by the three NON-square cells in board positions (row, col).
LAYOUT_POS = {}
from arrangement import LAYOUT, IDX
for r in range(3):
    for c in range(3):
        LAYOUT_POS[(r + 1, c + 1)] = IDX[LAYOUT[r][c]]
BREMNER_LABELS = {
    'I': [(2, 3), (3, 2), (3, 3)], 'II': [(1, 1), (2, 2), (3, 3)],
    'III': [(2, 1), (2, 2), (2, 3)], 'IV': [(1, 1), (1, 3), (3, 2)],
    'V': [(1, 1), (1, 2), (1, 3)], 'VI': [(1, 1), (1, 3), (3, 3)],
    'VII': [(1, 1), (1, 2), (3, 2)], 'VIII': [(1, 1), (2, 1), (3, 2)],
    'IX': [(1, 1), (1, 2), (2, 2)], 'X': [(1, 1), (1, 2), (3, 1)],
    'XI': [(1, 1), (1, 2), (3, 3)], 'XII': [(1, 1), (1, 3), (2, 2)],
    'XIII': [(1, 1), (2, 3), (3, 2)], 'XIV': [(1, 2), (2, 1), (3, 2)],
    'XV': [(1, 1), (2, 2), (2, 3)], 'XVI': [(1, 2), (2, 1), (2, 2)],
}


def bremner_label(six):
    for lab, pos in BREMNER_LABELS.items():
        nonsq = sum(1 << LAYOUT_POS[p] for p in pos)
        if canon_set(FULL ^ nonsq) == canon_set(six):
            return lab
    raise ValueError


# ---------------------------------------------------------------- F2 linear algebra
def span(gens):
    S = {0}
    for g in gens:
        S |= {s ^ g for s in S}
    return frozenset(S)


def reduce_basis(vectors):
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return basis


def dim(S):
    return len(S).bit_length() - 1


def subspaces(ambient_basis):
    """All subspaces of span(ambient_basis), as frozensets of members."""
    amb = sorted(span(ambient_basis))
    result = {frozenset([0])}
    frontier = [frozenset([0])]
    while frontier:
        new = []
        for S in frontier:
            for v in amb:
                if v not in S:
                    T = S | frozenset(s ^ v for s in S)
                    if T not in result:
                        result.add(T)
                        new.append(T)
        frontier = new
    return result


# ---------------------------------------------------------------- invariants
def local_type(W, Lp):
    """Singularity type over a crossing point with line set Lp, and d = dim W_p."""
    Wp = frozenset(T & Lp for T in W)
    d = dim(Wp)
    k = popcount(Lp)
    if d == 0:
        return 'smooth', 0
    if d == 1:
        T0 = max(Wp)
        return {1: 'smooth', 2: 'A1', 3: 'D4'}[popcount(T0)], 1
    if d == 2 and k == 3:
        # W_p = {T : |T & U| even} for a unique non-empty U inside Lp
        for U in range(1, 8):
            Umask = sum(1 << c for i, c in enumerate(bits(Lp)) if U >> i & 1)
            if all(popcount(T & Umask) % 2 == 0 for T in Wp):
                return {1: 'smooth', 2: 'A3', 3: 'Q4'}[popcount(Umask)], 2
        raise AssertionError
    if d == 2 and k == 2:
        return 'smooth', 2
    if d == 3:
        return 'A1', 3
    raise AssertionError


MILNOR = {'A1': 1, 'A3': 3, 'D4': 4, 'Q4': 1}


def invariants(W):
    r = dim(W)
    supp = 0
    for T in W:
        supp |= T
    n = popcount(supp)
    sings = Counter()
    pts_data = []
    q4pts = []
    for p, Lp in POINTS.items():
        t, d = local_type(W, Lp)
        pts_data.append((Lp, d))
        if t != 'smooth':
            sings[t] += 2 ** (r - d)
        if t == 'Q4':
            q4pts.append(p)
    chi = sum(((popcount(T) // 2 - 1) * (popcount(T) // 2 - 2)) // 2 for T in W)
    pg = sum(((popcount(T) // 2 - 1) * (popcount(T) // 2 - 2)) // 2 for T in W if popcount(T) >= 6)
    # K_Y^2 = 2^r (n/2-3)^2, kept as 4*K^2 to stay integral
    K2x4 = 2 ** r * (n - 6) ** 2
    assert K2x4 % 4 == 0
    K2 = K2x4 // 4 - sings['Q4']
    # Euler number by stratification (only branch lines = support matter)
    lines = bits(supp)
    cross = [(Lp & supp, d) for (Lp, d) in pts_data if popcount(Lp & supp) >= 2]
    e_union = 2 * n - sum(popcount(L) - 1 for L, _ in cross)
    e_U = 3 - e_union
    e = 2 ** r * e_U
    for c in lines:
        on = sum(1 for L, _ in cross if L >> c & 1)
        e += 2 ** (r - 1) * (2 - on)
    for L, d in cross:
        e += 2 ** (r - d)
    e_res = e + sum(MILNOR[t] * k for t, k in sings.items())
    assert 12 * chi == K2 + e_res, (sorted(W), chi, K2, e_res)
    # classification
    if n <= 5:
        kind = 'rational'
    elif n == 6:
        if sings['Q4']:
            kind = 'rational'
        elif pg == 1:
            kind = 'K3'
        else:
            kind = 'Enriques'
    else:
        # n = 7: K of the resolution is (1/2) pi^*(H - sum E_P) over the blow-up
        # of the base at the s points of type Q4 (REPORT.md, Lemma 3)
        s = len(q4pts)
        if s == 0:
            kind = 'general type'
        elif s == 1:
            kind = 'properly elliptic'
        elif s == 2 or all(det3(q4pts[0], q4pts[1], p) == 0 for p in q4pts[2:]):
            kind = 'K3 (non-minimal)' if pg == 1 else 'Enriques (non-minimal)'
            assert pg <= 1
        else:
            kind = 'rational'
            assert pg == 0
    return dict(r=r, n=n, supp=supp, chi=chi, pg=pg, K2=K2, e=e_res,
                sings=dict(sings), kind=kind, q4=[list(p) for p in q4pts])


def canon_W(W):
    return min(tuple(sorted(act(g, T) for T in W)) for g in D4)


def describe_W(W):
    """Short description: the non-zero members by size."""
    mem = sorted((T for T in W if T), key=lambda T: (popcount(T), T))
    return [setname(T) for T in mem]


def main():
    sevens = {}
    for comb in combinations(range(9), 7):
        A = sum(1 << c for c in comb)
        sevens.setdefault(canon_set(A), A)
    reps7 = sorted(sevens.values(), key=lambda A: canon_set(A))
    assert len(reps7) == 8

    catalogue = {}          # canonical W -> invariants (global, up to D4)
    per_A = {}
    for A in reps7:
        Abits = bits(A)
        E_A = [(1 << Abits[0]) | (1 << c) for c in Abits[1:]]
        stab = [g for g in D4 if act(g, A) == A]
        classes = {}
        for W in subspaces(E_A):
            key_A = min(tuple(sorted(act(g, T) for T in W)) for g in stab)
            if key_A in classes:
                continue
            # invariants are computed on the stored representatives themselves, so that
            # the coordinates of 'supp' and 'q4' match the stored masks
            inv = invariants(frozenset(key_A))
            key = canon_W(W)
            if key not in catalogue:
                catalogue[key] = invariants(frozenset(key))
            classes[key_A] = (key, inv)
        per_A[A] = classes
    return reps7, catalogue, per_A


def signature(inv):
    s = ', '.join(f"{k} {t}" for t, k in sorted(inv['sings'].items()))
    return s or 'smooth'


if __name__ == '__main__':
    reps7, catalogue, per_A = main()
    out = []
    out.append('Seven-square configurations (complement = released pair):')
    names = {}
    for k, A in enumerate(reps7):
        rel = FULL ^ A
        triples = [Lp for Lp in TRIPLE.values() if Lp & A == Lp]
        names[A] = f"A{k + 1}"
        out.append(f"  A{k + 1}: released {setname(rel)}; board {board_picture(A)}; "
                   f"collinear triples inside: {len(triples)}; |Stab| = "
                   f"{sum(1 for g in D4 if act(g, A) == A)}")
    out.append('')
    out.append('Global catalogue of quotient types (W up to D4, support <= 7):')
    tally = Counter()
    for key, inv in catalogue.items():
        tally[(inv['r'], inv['n'], inv['kind'])] += 1
    for (r, n, kind), cnt in sorted(tally.items()):
        out.append(f"  dim W = {r}, {n} branch lines, {kind}: {cnt}")
    out.append('')
    for A in reps7:
        classes = per_A[A]
        out.append(f"{names[A]} = all cells but {setname(FULL ^ A)}: "
                   f"{len(classes)} quotients up to Stab(A)")
        t = Counter()
        for key_A, (key, inv) in classes.items():
            t[(inv['r'], inv['n'], inv['kind'], signature(inv), inv['chi'], inv['pg'], inv['K2'])] += 1
        for (r, n, kind, sg, chi, pg, K2), cnt in sorted(t.items()):
            out.append(f"   r={r} n={n} {kind:22s} chi={chi} pg={pg} K^2={K2:3d}  [{sg}]  x{cnt}")
        out.append('')
    txt = '\n'.join(out)
    print(txt)
    with open(os.path.join(HERE, 'catalogue.txt'), 'w') as f:
        f.write(txt + '\n')
    js = []
    for key, inv in sorted(catalogue.items()):
        js.append(dict(W_masks=[T for T in key if T], **{k: v for k, v in inv.items()}))
    with open(os.path.join(HERE, 'catalogue.json'), 'w') as f:
        json.dump(dict(cell_bits={str(c): cellname(c) for c in range(9)},
                       sevens={names[A]: dict(mask=A, cells=[cellname(c) for c in bits(A)],
                                              released=[cellname(c) for c in bits(FULL ^ A)])
                               for A in reps7},
                       quotients=js), f, separators=(',', ':'))
