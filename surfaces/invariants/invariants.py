"""Numerical invariants of the minimal resolutions of the 28 surfaces X_A.

Three independent methods, cross-checked exactly (Fractions / integers):

  (H) Hirzebruch: Kummer cover of exponent n = 2 of P^2 blown up at the triple
      points of the sub-arrangement A (Hirzebruch 1983); for n = 2 this cover IS
      the minimal resolution of X_A (see REPORT.md, section 2).
      e by additivity over strata, K^2 from the ramification formula, then
      Hirzebruch's closed formulas in t2, t3, f0, f1 as a second evaluation.
  (P) Pardini: eigensheaf decomposition pi_* O_X = sum_I L_I^{-1}, L_I = O(|I|/2)
      over even subsets I of A; gives chi(O), p_g, q directly; K = pi^*((k/2-3)H).
  (C) Complete intersection of k-3 quadrics in P^(k-1): Hilbert polynomial for
      chi(O), Chern classes of the smooth complete intersection for e, plus one
      for each node (Milnor number 1 = Euler number of the exceptional curve - 1).

Also: Hodge numbers, signature, eigen-piece dimensions of H^2, crude Picard
bounds, and the node counts against the published thresholds for big cotangent
bundles.  Writes invariants.json and invariants_table.md.

  python surfaces/invariants/invariants.py
"""
import json
import os
from fractions import Fraction as Fr
from itertools import combinations
from math import comb, floor

from arrangement import CELLS, form, det3, normalize, cross

HERE = os.path.dirname(os.path.abspath(__file__))


def h0_P2(d):
    return comb(d + 2, 2) if d >= 0 else 0


def chi_P2(d):
    return Fr((d + 1) * (d + 2), 2)


# ------------------------------------------------------------------ method H
def hirzebruch(k, t2, t3):
    n = 2
    f0 = t2 + t3
    f1 = 2 * t2 + 3 * t3
    # e by strata: complement, open lines, double points, exceptional curves.
    e_U = 3 - 2 * k + f1 - f0
    e_lines = 2 * k - f1
    e = (n ** (k - 1) * e_U + n ** (k - 2) * e_lines + n ** (k - 3) * t2
         + t3 * (n ** (k - 2) * (2 - 3) + 3 * n ** (k - 3)))
    # K = pi^*(K_P^ + (1-1/n) B), B = sum strict transforms + sum E_p
    a = Fr(1) - Fr(1, n)
    Dsq = (a * k - 3) ** 2 - t3 * (1 + a - a * 3) ** 2
    K2 = n ** (k - 1) * Dsq
    # Hirzebruch's closed formulas
    c2_closed = n ** (k - 3) * (n ** 2 * (3 - 2 * k + f1 - f0) + 2 * n * (k - f1 + f0) + f1 - t2)
    c12_closed = n ** (k - 3) * (n ** 2 * (-5 * k + 9 + 3 * f1 - 4 * f0) + 4 * n * (k - f1 + f0) + k + t2 + f1 - f0)
    assert e == c2_closed and K2 == c12_closed, (e, c2_closed, K2, c12_closed)
    return {"e": int(e), "K2": int(K2), "chi": Fr(int(K2) + int(e), 12)}


# ------------------------------------------------------------------ method P
def pardini(k):
    chi = Fr(0)
    pg = 0
    q = 0
    for size in range(0, k + 1, 2):
        mult = comb(k, size)
        d = -size // 2
        chi += mult * chi_P2(d)
        pg += mult * h0_P2(-3 - d)      # h^2(O(d)) = h^0(O(-3-d))
        q += 0                          # h^1(P^2, O(d)) = 0 for all d
    K2 = 2 ** (k - 1) * (Fr(k, 2) - 3) ** 2
    e = 12 * chi - K2
    return {"chi": chi, "pg": pg, "q": q, "K2": K2, "e": e}


# ------------------------------------------------------------------ method C
def complete_intersection(k, nodes):
    r = k - 3            # number of quadrics
    N = k - 1            # ambient P^N
    # Hilbert polynomial of a complete intersection of r quadrics: chi(O_X(t))
    def hilb(t):
        return sum((-1) ** j * comb(r, j) * Fr(binom_poly(t - 2 * j + N, N)) for j in range(r + 1))
    chi = hilb(0)
    deg = 2 ** r
    # c(T_X) = (1+h)^(N+1) / (1+2h)^r ; coefficient of h^2
    c2coef = comb(N + 1, 2) - 2 * r * (N + 1) + 2 * r * (r + 1)
    e_smooth = deg * c2coef
    K2 = (k - 6) ** 2 * deg
    return {"chi": chi, "e": e_smooth, "K2": K2, "deg": deg, "e_nodal_singular": e_smooth - nodes}


def binom_poly(x, n):
    """Binomial coefficient C(x, n) as a polynomial in integer x (valid for negative x too)."""
    num = Fr(1)
    for i in range(n):
        num *= (x - i)
    for i in range(1, n + 1):
        num /= i
    return num


# ------------------------------------------------------------------ eigen-pieces
def eigen_pieces(A):
    """Dimensions h_I of the chi_I-isotypic parts of H^2(X~_A), for even I subset A.

    h_empty = b2(P^) = 1 + t3(A); for I nonempty h_I = e(P^) - e(B_I), with
    B_I the branch divisor of the double cover X~/ker(chi_I) -> P^ (strict
    transforms of the lines of I, plus E_p for each triple point p of A meeting
    I in an odd number of lines)."""
    A = sorted(A)
    trip = []
    for a, b, c in combinations(A, 3):
        if det3(form(a), form(b), form(c)) == 0:
            trip.append({a, b, c})
    t3 = len(trip)
    eP = 3 + t3
    pieces = []
    for size in range(2, len(A) + 1, 2):
        for I in combinations(A, size):
            Is = set(I)
            odd = [p for p in trip if len(Is & p) % 2 == 1]
            ncomp = size + len(odd)
            nodes = 0
            for a, b in combinations(I, 2):
                if not any({a, b} <= p for p in trip):
                    nodes += 1
            nodes += sum(len(Is & p) for p in odd)
            eB = 2 * ncomp - nodes
            t3I = sum(1 for p in trip if p <= Is)
            pieces.append({"I": I, "size": size, "h": eP - eB, "t3_I": t3I})
    return {"trivial": 1 + t3, "pieces": pieces}


# ------------------------------------------------------------------ thresholds
def thresholds(K2, e):
    s = e - K2  # c2 - c1^2 > 0 here
    return {
        "bogomolov_c1sq_gt_c2": K2 > e,
        "btva_lmin": floor(Fr(9, 8) * s) + 1,                 # l > 9/8 (c2 - c1^2)
        "rr14_min": floor(Fr(4, 3) * s) + 1,                  # 2 s2(Y) + 3/2 l > 0
        "bdo_corrected_min": floor(Fr(18, 11) * s) + 1,       # BTVA Remark 4.3
        "miyaoka_max_nodes": floor(Fr(2, 9) * (3 * e - K2)),  # orbifold BMY
        "lu_miyaoka_Delta": 3 * e - K2,
    }


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    rows = []
    for c in cfg["configurations"]:
        k, t2, t3 = c["k"], c["t2"], c["t3"]
        A = [tuple(x) for x in c["cells"]]
        nodes = c["nodes"]
        H = hirzebruch(k, t2, t3)
        P = pardini(k)
        C = complete_intersection(k, nodes)
        assert H["e"] == P["e"] == C["e"], (c["name"], H, P, C)
        assert H["K2"] == P["K2"] == C["K2"]
        assert H["chi"] == P["chi"] == C["chi"]
        e, K2, chi = H["e"], H["K2"], int(P["chi"])
        pg, q = P["pg"], P["q"]
        assert pg == chi - 1 + q
        h11 = e - 2 - 2 * pg
        b2 = e - 2
        tau = Fr(K2 - 2 * e, 3)
        assert tau == (2 * pg + 2) - h11  # b+ - b- with b+ = 2pg+1, b- = h11-1
        ep = eigen_pieces(A)
        assert ep["trivial"] + sum(p["h"] for p in ep["pieces"]) == b2, c["name"]
        # crude Picard lower bound: pieces |I| <= 4 are H^2 of rational double planes
        # (all algebraic); a |I| = 6 piece has transcendental rank <= 6 - t3(I);
        # a |I| = 8 piece (double octic plane) has transcendental rank <= 15 - t3(I).
        trans_max = 0
        for p in ep["pieces"]:
            if p["size"] == 6:
                # the piece is birational to the K3 double plane over the 6 lines of I,
                # whose anti-invariant H^2 has dimension 6 - t3(I); the transcendental
                # lattice is a birational invariant, so rank T_I <= 6 - t3(I) <= h_I.
                assert p["h"] >= 6 - p["t3_I"]
                trans_max += 6 - p["t3_I"]
            elif p["size"] == 8:
                trans_max += 15 - p["t3_I"]
        rho_lower = b2 - trans_max
        n6 = sum(1 for p in ep["pieces"] if p["size"] == 6)
        n8 = sum(1 for p in ep["pieces"] if p["size"] == 8)
        rho_upper = h11 if k >= 7 else 20
        row = {
            "name": c["name"], "k": k, "board": c["board"], "t2": t2, "t3": t3, "nodes": nodes,
            "K2": K2, "c2": e, "chi": chi, "pg": pg, "q": q, "h11": h11, "b2": b2,
            "signature": int(tau), "c1sq_minus_c2": K2 - e,
            "kodaira_dimension": 0 if k == 6 else 2,
            "minimal": True,
            "degree_in_P": C["deg"],
            "e_singular_surface": C["e_nodal_singular"],
            "eigen_piece_dims": {"trivial": ep["trivial"],
                                 "by_size": {s: sorted(p["h"] for p in ep["pieces"] if p["size"] == s)
                                             for s in range(2, k + 1, 2)}},
            "pieces_with_transcendental_part": {"size6": n6, "size8": n8},
            "picard_lower_crude": rho_lower, "picard_upper": rho_upper,
        }
        if k >= 7:
            row.update(thresholds(K2, e))
            row["orbifold_c2"] = Fr(e) - Fr(3, 2) * nodes
            row["rr14_s2Y_plus_s2orb"] = 2 * (K2 - e) + Fr(3, 2) * nodes
            row["btva_applies"] = nodes >= row["btva_lmin"]
            row["rr14_applies"] = nodes >= row["rr14_min"]
            # double cover branched exactly at the nodes over an even number of triple
            # points (REPORT.md section 6): the largest such set
            s_even = t3 if t3 % 2 == 0 else t3 - 1
            nb = s_even * 2 ** (k - 4)
            row["even_cover_branch_nodes"] = nb
            row["even_cover_K2"] = 2 * K2
            row["even_cover_c2"] = 2 * e - 3 * nb
            row["even_cover_c1sq_minus_c2"] = 2 * K2 - (2 * e - 3 * nb)
            row["orbifold_s2"] = K2 - row["orbifold_c2"]
        rows.append(row)
    def js(o):
        if isinstance(o, Fr):
            return str(o)
        raise TypeError
    json.dump(rows, open(os.path.join(HERE, "invariants.json"), "w"), indent=1, default=js)

    # markdown table
    lines = []
    lines.append("| name | board | t2 | t3 | nodes | K^2 | c2 | chi | p_g | q | h^{1,1} | b2 | c1^2-c2 | rho (crude) |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        lines.append("| %s | `%s` | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d..%d |" % (
            r["name"], r["board"], r["t2"], r["t3"], r["nodes"], r["K2"], r["c2"], r["chi"], r["pg"], r["q"],
            r["h11"], r["b2"], r["c1sq_minus_c2"], r["picard_lower_crude"], r["picard_upper"]))
    lines.append("")
    lines.append("| name | nodes | Miyaoka max nodes | BTVA l_min | RR14 min | BDO (corrected) min | orbifold c2 | K^2 - c2_orb | 2s2(Y)+3l/2 | BTVA | RR14 | even cover: branch nodes, K^2, c2, c1^2-c2 |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        if r["k"] < 7:
            continue
        lines.append("| %s | %d | %d | %d | %d | %d | %s | %s | %s | %s | %s | %d, %d, %d, %d |" % (
            r["name"], r["nodes"], r["miyaoka_max_nodes"], r["btva_lmin"], r["rr14_min"], r["bdo_corrected_min"],
            r["orbifold_c2"], r["orbifold_s2"], r["rr14_s2Y_plus_s2orb"], "yes" if r["btva_applies"] else "no",
            "yes" if r["rr14_applies"] else "no", r["even_cover_branch_nodes"], r["even_cover_K2"],
            r["even_cover_c2"], r["even_cover_c1sq_minus_c2"]))
    open(os.path.join(HERE, "invariants_table.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    for r in rows:
        print(r["name"], "eigen-piece dims:", r["eigen_piece_dims"])


if __name__ == "__main__":
    main()
