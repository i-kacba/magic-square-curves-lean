"""Branch patterns ("masks") of rational plane curves with a low-genus lift to X_A.

A pattern for a cell set A and plane degree d is a multiset {e_1, ..., e_b} (b <= 4) of
non-empty masks e_j, each a set of kept cells whose lines pass through one point
(a singleton, any pair, or a concurrent kept triple), such that, with h_c = #{j : c in e_j}:

  (P1) parity:   h_c = d (mod 2) for every c in A;
  (P2) contact:  sum_j low_j(c) <= d for every c in A, where low_j(c) = 1 if c in e_j,
                 = 2 if e_j is pinned (|e_j| >= 2) at a crossing p lying on l_c, c not in e_j,
                 and 0 otherwise;
  (P3) delta:    sum_p C(k_p, 2) <= (d-1)(d-2)/2, k_p = number of pinned masks at p.

See REPORT.md, Theorem BC1 and Lemma BC2, for why these conditions are necessary.
Patterns are reduced modulo the stabiliser of A in the board group.
"""
from collections import Counter
from itertools import combinations_with_replacement
from math import comb

from arrangement import CELLS, INDEX, crossing_points, stabiliser


def masks_of(A):
    """All admissible masks for kept set A: list of (frozenset mask, pinned point or None)."""
    A = frozenset(A)
    out = [(frozenset([c]), None) for c in sorted(A)]
    pts = crossing_points(A)
    for p, through in sorted(pts.items()):
        through = sorted(through)
        # pairs and (if concurrent) the triple at p
        for a in range(len(through)):
            for b in range(a + 1, len(through)):
                out.append((frozenset([through[a], through[b]]), p))
        if len(through) == 3:
            out.append((frozenset(through), p))
    return out, pts


def enumerate_patterns(A, d, max_b=4):
    """Return (counts, representatives).  Each representative is a tuple of masks (frozensets),
    canonically ordered; counts records the pruning statistics before symmetry reduction."""
    A = frozenset(A)
    masks, pts = masks_of(A)
    pin = {m: p for m, p in masks}
    stab = stabiliser(A)
    counts = Counter()
    reps = {}
    for b in range(0, max_b + 1):
        for cand in combinations_with_replacement(range(len(masks)), b):
            ms = [masks[i][0] for i in cand]
            h = Counter()
            for m in ms:
                for c in m:
                    h[c] += 1
            if any((h[c] - d) % 2 for c in A):
                continue
            counts['parity', b] += 1
            low = Counter()
            groups = Counter()
            for m in ms:
                p = pin[m]
                for c in m:
                    low[c] += 1
                if p is not None:
                    groups[p] += 1
                    for c in pts[p]:
                        if c not in m:
                            low[c] += 2
            if any(low[c] > d for c in A):
                continue
            if sum(comb(k, 2) for k in groups.values()) > (d - 1) * (d - 2) // 2:
                continue
            counts['admissible', b] += 1
            key = canonical(ms, stab)
            reps.setdefault(key, None)
    return counts, sorted(reps, key=lambda k: (len(k), k))


def mask_code(m):
    """Integer code of a mask: bit INDEX[c] set for c in m."""
    return sum(1 << INDEX[c] for c in m)


def canonical(ms, stab):
    best = None
    for g, _ in stab:
        key = tuple(sorted(mask_code(frozenset(g[c] for c in m)) for m in ms))
        if best is None or key < best:
            best = key
    return best


def decode(code):
    return frozenset(c for c in CELLS if code >> INDEX[c] & 1)


if __name__ == '__main__':
    import sys
    from arrangement import orbit_reps, name_of
    ks = [int(x) for x in sys.argv[1:]] or [9]
    for k in ks:
        for A, _ in orbit_reps(k):
            for d in (1, 2, 3, 4, 5):
                counts, reps = enumerate_patterns(A, d)
                byb = Counter(len(r) for r in reps)
                print(name_of(A), d,
                      'parity', sum(v for (s, b), v in counts.items() if s == 'parity'),
                      'admissible', sum(v for (s, b), v in counts.items() if s == 'admissible'),
                      'orbits', dict(sorted(byb.items())), flush=True)
