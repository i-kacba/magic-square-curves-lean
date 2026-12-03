"""The parity part of the genus-one filter (GENUS-ONE-FILTER.md, Corollary 3) applied to the region left by the
degree bound.

Uses the three Miyaoka inequalities exactly as implemented by the nine-genus1 track (`survives` from
nine/genus-one/scripts/survivors.py, imported read-only) and replaces their least admissible S2 by the least S2
compatible with the parity constraints:
  genus of the normalised plane image 1 (b = 0):  d even and every m_P even;
  genus of the normalised plane image 0 (b = 4):  at most four of the eight m_P odd.
Least S2 is a lower bound for the true S2 in both cases, so the surviving set is a superset (a valid filter).
Run from the repository root: python3 -B carlson/genus_one_filter.py   (about a minute)
"""
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "nine", "genus-one", "scripts"))
from survivors import s2_integer, survives  # noqa: E402


def s2_all_even(S1):
    if S1 % 2:
        return None
    return 4 * s2_integer(S1 // 2)


def s2_at_most_four_odd(S1):
    """Least sum of squares of 8 non-negative integers with sum S1 and at most four of them odd."""
    q = S1 // 8
    vals = range(max(0, q - 3), q + 5)
    best = {(0, 0): 0}  # (sum, #odd) -> least sum of squares, after k entries
    for _ in range(8):
        nxt = {}
        for (s, o), sq in best.items():
            for v in vals:
                key = (s + v, o + (v % 2))
                if key[0] > S1 or key[1] > 4:
                    continue
                if sq + v * v < nxt.get(key, 10**18):
                    nxt[key] = sq + v * v
        best = nxt
    cands = [sq for (s, o), sq in best.items() if s == S1]
    return min(cands) if cands else None


DMAX = 160
plain, g1, g0 = {}, {}, {}
for d in range(1, DMAX + 1):
    for S1 in range(0, 3 * d + 1):
        if survives(d, S1, s2_integer(S1)):
            plain.setdefault(d, []).append(S1)
            if d % 2 == 0:
                s2 = s2_all_even(S1)
                if s2 is not None and survives(d, S1, s2):
                    g1.setdefault(d, []).append(S1)
            s2 = s2_at_most_four_odd(S1)
            if s2 is not None and survives(d, S1, s2):
                g0.setdefault(d, []).append(S1)

count = lambda D, lo: sum(len(v) for d, v in D.items() if d >= lo)
print("surviving (d, S1) pairs with d >= 6 (integer least S2, as in survivors.py):", count(plain, 6))
print("  of which compatible with a genus-1 plane image (d even, all m_P even):", count(g1, 6),
      "; largest d:", max(g1))
print("  of which compatible with a rational plane image (at most four odd m_P):", count(g0, 6),
      "; largest d:", max(g0))
print("degrees 6..20 with a survivor: genus-1 image", sorted(d for d in g1 if 6 <= d <= 20),
      "; rational image", sorted(d for d in g0 if 6 <= d <= 20))
