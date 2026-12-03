"""Exact decision for the pairs (d, S1) left undecided by the witness heuristic of survivors3.py (PART4.md, section 3).

usage:  python3 undecided.py        (exact integer arithmetic; about a minute)

For a pair (d, S1) surviving Miyaoka's inequalities with S2 = S1^2/8, the question is whether an INTEGER vector
m = (A1, A2, B1, B2, O1, O2, O3, O4) with sum S1 satisfies all unconditional conditions of Part 3, section 1.3.
Miyaoka's forms decrease in S2 = sum m_P^2, so there is a largest admissible S2; the script finds it by
bisection and then searches all integer vectors with sum S1, sum of squares <= that bound and all line sums
<= d by depth-first search with the bound  (remaining sum)^2 / (remaining coordinates)  on the missing squares.
The search is exhaustive, so "no vector" is a proof (given the conditions).  For comparison the script prints
whether the pair survives the Bezout step of the symmetric relaxation of Part 2 (data/kill_table.json).
"""
import json
import os
from fractions import Fraction as Fr

from survivors import survives
from survivors3 import LINES, unconditional

here = os.path.dirname(os.path.abspath(__file__))
UNDECIDED = [(4, 11), (4, 12), (5, 13), (5, 14), (5, 15), (6, 15), (6, 16), (6, 17), (7, 17), (7, 18), (7, 19),
             (8, 21), (9, 22), (9, 23), (10, 25), (11, 26), (12, 28), (14, 31), (15, 32), (19, 38), (22, 42),
             (26, 47), (31, 53), (37, 60), (44, 68), (45, 69), (57, 82), (58, 83), (59, 84), (97, 122), (98, 123),
             (99, 124), (117, 141), (118, 142), (131, 154), (143, 165)]


def s2max(d, S1):
    lo = -(-S1 * S1 // 8)                       # smallest integer S2 >= S1^2/8
    if not survives(d, S1, lo):
        return None
    hi = lo
    while survives(d, S1, hi + 1024):
        hi += 1024
    hi += 1024                                  # survives(lo) true, survives(hi) false
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if survives(d, S1, mid) else (lo, mid)
    return lo


def search(d, S1, bound):
    """First integer vector satisfying everything, or None; also the number of vectors visited."""
    m = [0] * 8
    visited = [0]

    def rec(k, rest, sq):
        if k == 8:
            visited[0] += 1
            return tuple(m) if rest == 0 and unconditional(d, m) else None
        left = 8 - k
        for v in range(min(rest, d), -1, -1):
            r2 = rest - v
            # minimal sum of squares of the remaining left-1 coordinates with sum r2
            if left > 1:
                q, r = divmod(r2, left - 1)
                minsq = (left - 1 - r) * q * q + r * (q + 1) * (q + 1)
            else:
                minsq = 0 if r2 == 0 else None
            if minsq is None or sq + v * v + minsq > bound:
                continue
            m[k] = v
            if any(sum(m[i] for i in L if i <= k) > d for L in LINES):
                continue
            w = rec(k + 1, r2, sq + v * v)
            if w:
                return w
        m[k] = 0
        return None

    return rec(0, S1, 0), visited[0]


if __name__ == "__main__":
    bez = {tuple(x) for x in json.load(open(os.path.join(here, "..", "data", "kill_table.json")))["Bezout"]}
    alive, dead = [], []
    print("  d   S1   S1^2/8   max S2   relaxed Bezout (Part 2)   exact")
    for d, S1 in UNDECIDED:
        b = s2max(d, S1)
        if b is None:                           # Miyaoka fails already at the smallest INTEGER S2 >= S1^2/8
            b, (w, n) = -(-S1 * S1 // 8) - 1, (None, 0)
        else:
            w, n = search(d, S1, b)
        print("%4d %4d %8.1f %8d   %-24s  %s" % (d, S1, S1 * S1 / 8, b, "survives" if (d, S1) in bez else "excluded",
                                                 "vector " + " ".join(map(str, w)) if w else "NO VECTOR (%d leaves visited)" % n),
              flush=True)
        (alive if w else dead).append((d, S1))
    print("\nwith an admissible integer vector:", alive)
    print("without:", dead)
    print("of the 31 pairs with d >= 6: %d alive, %d dead; dead pairs that survive the relaxed Bezout step: %s"
          % (sum(d >= 6 for d, _ in alive), sum(d >= 6 for d, _ in dead), [x for x in dead if x in bez and x[0] >= 6]))
