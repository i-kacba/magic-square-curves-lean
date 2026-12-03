"""The conics of the canonical seven-square models (K.C = 2, C^2 = -4) and how they meet (PART3.md
section 2).

On X~_A (k = 7) every smooth rational curve is either one of the node curves (C^2 = -2, pairwise
disjoint) or has C^2 = -2 - K.C <= -4.  The conics lie over lines with n = 3 (Proposition 7.1 of
REPORT.md) and over the conics Q+- (conic_test.json).  Smooth rational curves of higher canonical degree
(the (-6)-curves on 7g, the (-10)-curves on 7d) are in curve_catalogue.py.  For each family we record:
  N       number of components (all smooth rational, C^2 = -4, K.C = 2),
  nodes   node curves met by one component (each once, transversally),
  partners  other components of the same family met by one component, and the number of points
            in which it meets each partner,
  over    the plane curve.
Incidences (REPORT.md section 7 and PART3.md section 2):
  * non-branch line L through a triple point p of A: a component meets 2^(n-2) distinct node curves
    over p, each once;
  * branch line l_c with n_c = 3: a component meets 2 node curves over each triple point on l_c;
    components of one branch line are disjoint;
  * non-branch line through a double point P = l_c cap l_d of A: a component C meets e_c(C) in
    2^(n-2) points over P;
  * conic Q tangent to l_c: a component C meets e_c(C) in 2 points over the tangency point.

  python surfaces/invariants/negative_curves.py
"""
import json
import os
from itertools import combinations

from arrangement import CELLS, form, det3, cross, normalize
from lines import special_lines, analyse

HERE = os.path.dirname(os.path.abspath(__file__))


def on(L, P):
    return sum(a * b for a, b in zip(L, P)) == 0


def points_on_line(L, A):
    """Multiple points of the sub-arrangement A lying on L (with the cells of A through them)."""
    pts = {}
    for a, b in combinations([c for c in A if normalize(form(c)) != L], 2):
        P = normalize(cross(form(a), form(b)))
        if on(L, P):
            pts.setdefault(P, set()).update((a, b))
    return pts


def triple_points(A):
    out = []
    for t in combinations(A, 3):
        if det3(*(form(c) for c in t)) == 0:
            out.append(normalize(cross(form(t[0]), form(t[1]))))
    return out


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    conics = json.load(open(os.path.join(HERE, "conic_test.json")))
    SL = special_lines()
    out = {}
    for c in cfg["configurations"]:
        if c["k"] != 7:
            continue
        A = [tuple(x) for x in c["cells"]]
        trip = set(triple_points(A))
        fams = []
        for s in SL:
            L = s["line"]
            r = analyse(L, A)
            if r["genus"] != 0:
                continue
            n = r["n"]
            if r["branch"]:
                cell = [x for x in A if normalize(form(x)) == L][0]
                tps = [P for P in trip if on(L, P)]
                fams.append({"over": s["equation"] if "equation" in s else str(L), "line": list(L),
                             "branch": True, "N": r["components"], "nodes_met": 2 * len(tps),
                             "partners": [], "degenerate": bool(s["cell_line"] or s["coincidence_pairs"])})
                continue
            pts = points_on_line(L, A)
            tps = [P for P, cs in pts.items() if len(cs) == 3]
            dps = [P for P, cs in pts.items() if len(cs) == 2]
            fams.append({"over": str(L), "line": list(L), "branch": False, "N": r["components"],
                         "nodes_met": 2 ** (n - 2) * len(tps),
                         "partners": [[sorted(map(list, pts[P])), 2 ** (n - 2)] for P in dps],
                         "degenerate": bool(s["cell_line"] or s["coincidence_pairs"])})
        for q in ("Q+", "Q-"):
            d = conics[q]["configs"][c["name"]]
            if d["genus"] == 0:
                fams.append({"over": q, "branch": False, "N": d["components"], "nodes_met": 0,
                             "partners": [[[t], 2] for t in d["tangent_in_A"]], "degenerate": False,
                             "note": "conic avoids the triple points of A; intersection graph = Cayley "
                                     "graph of G/<e_c0> on the images of the tangent cells (bipartite)"})
        out[c["name"]] = fams
        tot = sum(f["N"] for f in fams)
        print("%s: %d smooth rational (-4)-curves known in %d families" % (c["name"], tot, len(fams)))
        for f in fams:
            print("    over %-14s N=%-3d branch=%-5s nodes met=%d partners=%s degenerate=%s" % (
                f["over"], f["N"], f["branch"], f["nodes_met"],
                [(p[0], p[1]) for p in f["partners"]], f["degenerate"]))
    json.dump(out, open(os.path.join(HERE, "negative_curves.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
