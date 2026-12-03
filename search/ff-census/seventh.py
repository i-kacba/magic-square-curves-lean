"""Seventh cell over six-square curves.

For each class of a six-square census (run_census.py output, configurations 6a..6p): the root
forms, the exact map degree (analyze.map_degree), and for each of the three released cells c the
number n_c of zeros of odd multiplicity of the cell form L_c over the algebraic closure of F_p
(degree-weighted, including the point at infinity). Adding c to the six cells gives a seven-cell set
A + c; the preimage of the curve there is the double cover x_c^2 = L_c, of geometric genus
n_c/2 - 1 (n_c = 0: two copies of the curve). In a good chart the reduced form keeps its degree and
zeros can only merge (two odd zeros merge to an even one), so n_c(F_p) <= n_c(char 0) with the same
parity: the filter n_c(F_p) <= 4 keeps every candidate of genus <= 1. Candidates are then lift-tested
(lift.analyse).

Usage: python seventh.py RUNS.jsonl [--out cand.jsonl] [--lift]
"""
import argparse
import json

from flint import nmod_poly

import analyze
import lift

CELLS9 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def odd_zero_count(L, p):
    n = len(L) - 1
    f = nmod_poly([x % p for x in L], p)
    deg_f = f.degree()
    if deg_f < 0:
        return None  # zero form
    inf_mult = n - deg_f
    count = inf_mult % 2
    if deg_f > 0:
        _, facs = f.factor()
        for g, e in facs:
            if e % 2:
                count += g.degree()
    return count


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs")
    ap.add_argument("--out", default=None)
    ap.add_argument("--lift", action="store_true")
    a = ap.parse_args()
    outf = open(a.out, "w") if a.out else None
    tally = {}
    for line in open(a.runs):
        r = json.loads(line)
        p, e = r["p"], r["d"]
        A = [tuple(c) for c in r["cells"]]
        released = [c for c in CELLS9 if c not in A]
        for idx, c in enumerate(r["classes"]):
            if not c["nondeg"]:
                continue
            msd = (c["m"], c["S"], c["D"])
            xs = analyze.root_forms(r["cells"], e, p, msd)
            mu = analyze.map_degree(xs, p, e)
            if mu != 1:
                continue
            for rc in released:
                L = [(msd[0][k] + rc[0] * msd[1][k] + rc[1] * msd[2][k]) % p for k in range(2 * e + 1)]
                n = odd_zero_count(L, p)
                key = (r["name"], p, e, n)
                tally[key] = tally.get(key, 0) + 1
                if n is None or n > 4:
                    continue
                rec = {"name": r["name"], "p": p, "e": e, "index": idx, "released": list(rc), "n_odd": n,
                       "m": c["m"], "S": c["S"], "D": c["D"], "cells": r["cells"]}
                if a.lift:
                    res = lift.analyse(r["cells"], e, p, msd, N=30)
                    rec.update({k: v for k, v in res.items() if k not in ("lift_vector", "x")})
                    if res.get("lifts_to_precision"):
                        rec.update(char0(rec) or {})
                if outf:
                    outf.write(json.dumps(rec) + "\n")
                print("CAND", r["name"], "p=%d e=%d class %d released %s n_odd=%d" % (p, e, idx, rc, n),
                      {k: rec.get(k) for k in ("rigid", "lifts_to_precision", "residual_min_valuation", "n_odd_char0",
                                               "intersection_poly_rational")} if a.lift else "",
                      flush=True)
    hist = {}
    for (name, p, e, n), v in tally.items():
        hist.setdefault((p, e), {}).setdefault(n, 0)
        hist[(p, e)][n] += v
    for k in sorted(hist):
        print("HIST p=%d e=%d" % k, dict(sorted((x, y) for x, y in hist[k].items() if x is not None)))


def char0(rec, N=40):
    """For a rigid lifting candidate: the odd-zero count of the released cell on the p-adic lift, and a
    field test. The polynomial prod (T - S/D) over the intersection points with a kept cell line is
    independent of the parametrisation; its coefficients are rational if the curve is defined over Q
    (recognised by rational reconstruction, checked to have small height)."""
    import cypari2
    pari = cypari2.Pari()
    p, e = rec["p"], rec["e"]
    res = lift.analyse(rec["cells"], e, p, (rec["m"], rec["S"], rec["D"]), N=N)
    if not res.get("lifts_to_precision"):
        return None
    mod = p ** N
    pr = lift.Problem(rec["cells"], e, p)
    X = pr.unpack(res["lift_vector"])
    Y = {c: [v % mod for v in lift.polysq(X[c])] for c in pr.cells}
    # (m, S, D) from the three basis squares: solve rows (1, i, j) . (m, S, D) = y_b
    from fractions import Fraction
    B = [(1, lift.CI[b], lift.CJ[b]) for b in pr.basis]
    M = pari.matrix(3, 3, [x for row in B for x in row])
    Minv = M ** -1
    msd = []
    for r in range(3):
        coeffs = []
        for k in range(2 * e + 1):
            v = sum(Fraction(str(Minv[r, q])) * Y[pr.basis[q]][k] for q in range(3))
            coeffs.append(v.numerator * pow(v.denominator, -1, mod) % mod)
        msd.append(coeffs)
    m, S, D = msd
    rc = rec["released"]
    L = [(m[k] + rc[0] * S[k] + rc[1] * D[k]) % mod for k in range(2 * e + 1)]
    s = pari("'s")
    Lp = sum(pari("%d + O(%d^%d)" % (L[k], p, N)) * s ** k for k in range(2 * e + 1))
    n_odd = None
    try:
        fac = pari.factorpadic(Lp, p, N - 5)
        n_odd = sum(int(pari.poldegree(fac[0][i])) for i in range(int(pari.matsize(fac)[0])) if int(fac[1][i]) % 2)
        n_odd += (2 * e - int(pari.poldegree(Lp))) % 2
    except Exception:
        pass
    # intersection polynomial with the line of the first kept cell
    c0 = pr.cells[0]
    T = pari("'T")
    xc = sum(int(X[c0][k]) * s ** k for k in range(e + 1))
    rhs = sum(int(S[k]) * s ** k for k in range(2 * e + 1)) - T * sum(int(D[k]) * s ** k for k in range(2 * e + 1))
    R = pari.polresultant(xc, rhs, s)
    coeffs = [int(c) % mod for c in pari.Vec(R)]
    lead = coeffs[0]
    v = 0
    while lead % p == 0 and v < N:
        lead //= p
        v += 1
    rational = []
    for c in coeffs[1:]:
        a = c * pow(lead, -1, mod) % mod
        q = pari.bestappr(pari("Mod(%d, %d)" % (a, mod)))
        if pari.type(q) not in ("t_INT", "t_FRAC"):
            rational.append(False)  # no rational approximation of small height
            continue
        num, den = int(pari.numerator(q)), int(pari.denominator(q))
        ok = abs(num) * den < mod // p ** 8 if num else True
        rational.append(ok)
    return {"n_odd_char0": n_odd, "intersection_poly_rational": all(rational), "intersection_degree": len(coeffs) - 1}


if __name__ == "__main__":
    main()
