"""Compare the seven-square surfaces with the perfect-cuboid surface of Stoll-Testa.

The cuboid surface (arXiv:1009.0388) is the (Z/2)^6-cover of P^2 with coordinates
(a : b : c) = (a1^2 : a2^2 : a3^2) branched along the 7 lines
    a, b, c, a+b, b+c, c+a, a+b+c
(a1^2+a2^2 = b3^2, ..., a1^2+a2^2+a3^2 = c^2).  This script computes its
combinatorics and tests every 6- and 7-line sub-arrangement for projective
equivalence with the sub-arrangements of the nine cell lines.

  python surfaces/invariants/cuboid.py
"""
import json
import os
from fractions import Fraction
from itertools import combinations, permutations

from arrangement import det3, cross, normalize, form
from configurations import (mat_inv3, matmul, matvec, cols, proportional, squarefree_class)

HERE = os.path.dirname(os.path.abspath(__file__))

CUBOID = {"a": (1, 0, 0), "b": (0, 1, 0), "c": (0, 0, 1), "a+b": (1, 1, 0), "b+c": (0, 1, 1),
          "c+a": (1, 0, 1), "a+b+c": (1, 1, 1)}


def triples(vecs):
    return [t for t in combinations(sorted(vecs), 3) if det3(vecs[t[0]], vecs[t[1]], vecs[t[2]]) == 0]


def general_quadruples(vecs):
    keys = sorted(vecs)
    return [q for q in permutations(keys, 4)
            if all(det3(vecs[x], vecs[y], vecs[z]) != 0 for x, y, z in combinations(q, 3))]


def equivalent(V, W):
    """Projective equivalences between line sets V, W (dicts name -> vector)."""
    if len(V) != len(W):
        return []
    qa = general_quadruples(V)
    if not qa:
        return []
    frame = qa[0]
    Vv = [V[x] for x in frame]
    Vinv = mat_inv3(cols(Vv[:3]))
    a = matvec(Vinv, Vv[3])
    out = []
    for q in general_quadruples(W):
        Ww = [W[x] for x in q]
        Winv = mat_inv3(cols(Ww[:3]))
        b = matvec(Winv, Ww[3])
        if any(x == 0 for x in b):
            continue
        nu = [b[i] / a[i] for i in range(3)]
        Wd = [[Fraction(Ww[j][i]) * nu[j] for j in range(3)] for i in range(3)]
        M = matmul(Wd, Vinv)
        sigma, nus, used = {}, {}, set()
        for x in V:
            u = matvec(M, V[x])
            hit = next(((y, r) for y in W if y not in used
                        for r in [proportional(u, W[y])] if r is not None), None)
            if hit is None:
                break
            sigma[x], nus[x] = hit
            used.add(hit[0])
        else:
            out.append((sigma, nus))
    return out


def main():
    print("cuboid arrangement: triple points", len(triples(CUBOID)),
          "nodes", len(triples(CUBOID)) * 2 ** (7 - 4))
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    ours = {c["name"]: {str(tuple(x)): form(tuple(x)) for x in c["cells"]} for c in cfg["configurations"]}
    result = {"cuboid_triple_points": len(triples(CUBOID)), "six_line_matches": [], "seven_line_matches": []}
    for drop in sorted(CUBOID):
        sub = {k: v for k, v in CUBOID.items() if k != drop}
        t3 = len(triples(sub))
        matches = []
        for name, W in ours.items():
            if len(W) != 6:
                continue
            eq = equivalent(sub, W)
            if eq:
                classes = sorted({tuple(sorted({squarefree_class(nu[x] / nu[sorted(nu)[0]]) for x in nu}))
                                  for s, nu in eq})
                matches.append((name, len(eq), classes))
        print("cuboid minus %-6s t3=%d  equivalent to: %s" % (drop, t3, matches))
        result["six_line_matches"].append({"dropped": drop, "t3": t3,
                                           "matches": [[m[0], m[1], [list(c) for c in m[2]]] for m in matches]})
    for name, W in ours.items():
        if len(W) == 7 and equivalent(CUBOID, W):
            result["seven_line_matches"].append(name)
    print("seven-line matches:", result["seven_line_matches"])
    json.dump(result, open(os.path.join(HERE, "cuboid.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
