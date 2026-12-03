"""Ratio h1(y) / (3 c2(y) - c1^2(y)) over the cyclic quotient singularities that can be obtained
by contracting a chain of smooth rational curves on the minimal resolution of a seven-square
surface (PART3.md section 1.3).

On X~_A (k = 7) a smooth rational curve has C^2 = -2 (a node curve; these are pairwise disjoint)
or C^2 <= -4 (no lines on X_A in P^6).  So the admissible Hirzebruch-Jung strings
[b_1, ..., b_l] have b_i = 2 or b_i >= 4, and no two adjacent 2s.  The scan covers lengths <= 5
with entries in {2, 4, 5, 6, 8, 12} and length 6 with entries in {2, 4, 5}, up to reversal.

  python surfaces/invariants/chain_scan.py
"""
import json
import os
from fractions import Fraction as Fr
from itertools import product

import local_invariants as L

HERE = os.path.dirname(os.path.abspath(__file__))


def rq(chain):
    x = Fr(chain[-1])
    for b in reversed(chain[:-1]):
        x = b - 1 / x
    return x.numerator, x.denominator


def admissible(ch):
    return not any(ch[i] == 2 and ch[i + 1] == 2 for i in range(len(ch) - 1))


def main():
    seen = set()
    rows = []
    plans = [(k, (2, 4, 5, 6, 8, 12)) for k in range(1, 6)] + [(6, (2, 4, 5))]
    for k, entries in plans:
        for ch in product(entries, repeat=k):
            if not admissible(ch):
                continue
            key = min(ch, ch[::-1])
            if key in seen:
                continue
            seen.add(key)
            r, q = rq(list(ch))
            A = L.cubic_coefficient(r, q)
            w, bmy, _ = L.local_chern(r, q)
            h1 = w / 6 - A
            rows.append({"chain": list(key), "r": r, "q": q, "hbar0": str(A), "h1": str(h1),
                         "3c2_minus_c1sq": str(bmy), "ratio": float(h1 / bmy)})
    rows.sort(key=lambda x: -x["ratio"])
    json.dump({"count": len(rows), "top": rows[:40], "max_ratio": rows[0]["ratio"],
               "max_chain": rows[0]["chain"]}, open(os.path.join(HERE, "chain_scan.json"), "w"), indent=1)
    print("chains scanned:", len(rows))
    for x in rows[:10]:
        print("%.5f  %s  h1=%s" % (x["ratio"], x["chain"], x["h1"]))


if __name__ == "__main__":
    main()
