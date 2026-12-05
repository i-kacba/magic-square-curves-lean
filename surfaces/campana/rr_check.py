"""Control of the twisted-space solver against orbifold Riemann-Roch at large twist.

usage:  python3 rr_check.py [--quick]        (--quick skips the eight-line case, about 4 of the 6 minutes)

For a 2-torsion character chi_S of the cover, the reflexive sheaf S^[m](n) twisted by L_S differs from S^[m](n)
only at the 32|S| nodes with non-trivial inertia (holomorphic Lefschetz / Kawasaki):

    chi(V, S^[m](n) (x) L_S) = chi(V, S^[m](n)) - 8 |S| (-1)^m (m+1),
    chi(V, S^[m](n)) = (m+1)(32m^2 - 224m + 80 + 32(-1)^m + 96nm + 32n^2 - 96n)  (../../nine/genus-one/REPORT.md, 2.4).

At m = 1 and extra twist 6h the untwisted off-node dimension already equals chi (2016), and the twisted
dimension computed by twist.solve_S (sections of S^1 Omega((|S|/2 + 6) h) vanishing on D_S) must equal
2016 + 16|S|.  The cases cover parallel and crossing pairs, multiplicity 3 and all eight lines.
Output: out/rr_check.json.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
sys.path.insert(0, HERE)
from twist import ambient, solve_S, chi_reflexive  # noqa: E402

CASES = [[0, 1], [0, 3], [0, 6], [1, 4], [6, 7], [0, 1, 2, 3], [0, 1, 3, 4], [0, 3, 6, 7], list(range(8))]


def main():
    quick = "--quick" in sys.argv
    m, J = 1, 6
    rows = []
    amb = {}
    for S in CASES:
        if quick and len(S) == 8:
            continue
        n = len(S) // 2 + J
        if n not in amb:
            amb[n] = ambient(m, n, verbose=False)
        t0 = time.time()
        dim, _ = solve_S(S, amb[n], m, n)
        pred = chi_reflexive(m, J) - 8 * len(S) * (-1) ** m * (m + 1)
        rows.append({"S": S, "m": m, "J": J, "dim": dim, "prediction": pred, "ok": dim == pred,
                     "seconds": round(time.time() - t0, 1)})
        print("S=%s: computed %d, Riemann-Roch %d %s (%.0fs)" % (S, dim, pred, "ok" if dim == pred else "MISMATCH",
                                                             time.time() - t0), flush=True)
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    with open(os.path.join(HERE, "out", "rr_check.json"), "w") as fh:
        json.dump(rows, fh, indent=1)
    print("all agree" if all(r["ok"] for r in rows) else "DISAGREEMENT")


if __name__ == "__main__":
    main()
