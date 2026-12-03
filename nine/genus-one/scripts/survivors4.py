"""Admissible multiplicity vectors in a given plane degree, with the forms that vanish or are constant on them
(PART4.md, sections 2 and 3).

usage:  python3 survivors4.py D [D2 ...]      (exact integer arithmetic; exhaustive)

For each degree d the script lists ALL integer vectors m = (A1, A2, B1, B2, O1, O2, O3, O4) satisfying the
unconditional conditions of Part 3, section 1.3 (function `unconditional` of survivors3.py), grouped into
orbits of the dihedral group of the grid.  [Part 3 grouped them with a permutation that is not a symmetry of
the configuration; the class counts printed here replace those of Part 3, section 1.3.]

Two further necessary conditions come from the local normal forms of Part 1, section 8 (items 4 and 5): every
branch of the plane image at a triple point has multiplicity 1 (ramified) or 2 (unramified), and there are at
most four ramified branches; so at most four of the m_P are odd, and sum_P m_P (m_P - 1)/2 <= (d-1)(d-2)/2.
The script reports the counts with and without them (field "local" of each record).

For each class it records the statuses of the forms of formtable.py (V = vanishes on the curve, K = constant
multiple of dz^m, D = degree 0 with prescribed divisor) and prints a summary by the kind of constraints
available.  Output: ../data/survivors4_d{D}.json.
"""
import json
import os
import sys

from formtable import NAMES, load_forms, orbit, status
from survivors3 import LINES, unconditional

here = os.path.dirname(os.path.abspath(__file__))


def vectors(d):
    """All m in N^8 with every line sum <= d (Bezout), by depth-first search."""
    out = []
    m = [0] * 8

    def rec(k):
        if k == 8:
            out.append(tuple(m))
            return
        for v in range(d + 1):
            m[k] = v
            if all(sum(m[i] for i in L if i <= k) <= d for L in LINES):
                rec(k + 1)
            else:
                break
        m[k] = 0

    rec(0)
    return out


def classes(d):
    reps = {}
    for m in vectors(d):
        if sum(m) == 0:
            continue
        if unconditional(d, m):
            reps.setdefault(min(orbit(m)), 0)
            reps[min(orbit(m))] += 1
    return reps


def local_ok(d, m):
    return sum(x % 2 for x in m) <= 4 and sum(x * (x - 1) // 2 for x in m) <= (d - 1) * (d - 2) // 2


def is_omega4(f):
    return f[1] == 4 and f[2] == 0 and f[3] == () and not any(f[4])


def kind(V, K):
    Vp = [f for f in V if f[2] == 0 or f[0] == "tau"]        # the twisted forms of degree >= 7 may be multiples of tau
    if len(Vp) >= 2:
        return "two V"
    if len(Vp) == 1:
        return "one V + K" if K else "one V"
    return "K only" if K else "only omega_4"


if __name__ == "__main__":
    forms = load_forms()
    for d in map(int, sys.argv[1:]):
        reps = classes(d)
        rows = []
        for m in sorted(reps, key=lambda v: (sum(v), v)):
            V = [f for f in forms if status(f, d, m) == "V"]
            K = [f for f in forms if status(f, d, m) == "K" and not is_omega4(f)]
            rows.append({"m": list(m), "S1": sum(m), "orbit": reps[m], "local": local_ok(d, m), "kind": kind(V, K),
                         "V": sorted({(f[1], f[2]) for f in V}), "K": [[f[0], list(f[4])] for f in K]})
        json.dump(rows, open(os.path.join(here, "..", "data", "survivors4_d%d.json" % d), "w"))
        loc = [r for r in rows if r["local"]]
        print("d = %d: %d classes (%d vectors); with the local conditions: %d classes"
              % (d, len(rows), sum(reps.values()), len(loc)))
        print("   by S1 (all / local): %s" % {s: (sum(r["S1"] == s for r in rows), sum(r["S1"] == s for r in loc))
                                              for s in sorted({r["S1"] for r in rows})})
        for label, lst in (("all", rows), ("local", loc)):
            c = {}
            for r in lst:
                c[r["kind"]] = c.get(r["kind"], 0) + 1
            print("   constraints (%s): %s" % (label, c))
        for r in loc:
            if r["S1"] <= 3:
                print("   %-12s V: %s   K: %s" % (" ".join(NAMES[k] + ("^%d" % r["m"][k] if r["m"][k] > 1 else "")
                                                             for k in range(8) if r["m"][k]),
                                                  r["V"], [k[0] for k in r["K"]]))
