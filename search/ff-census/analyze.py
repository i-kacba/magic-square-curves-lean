"""Classify the non-degenerate census classes of a run file (output of run_census.py).

For every class: the degree mu of the map P^1 -> X_A onto its image (fibre size over a random point
of P^1(F_{p^k}), computed as the degree of a gcd of fibre polynomials with PARI), whether the map is
a Frobenius composite, the span rank of the root forms, and for birational classes the Hensel test
of lift.py (tangent space versus gauge orbit, then the residual valuation after Newton modulo p^N).

Usage: python analyze.py RUNS.jsonl [--N 30] [--out analysis.jsonl]
"""
import argparse
import json
import random

import cypari2

import lift

pari = cypari2.Pari()
pari.allocatemem(400 * 10**6, silent=True)


def root_forms(cells, d, p, msd):
    m, S, D = msd
    xs = []
    for (i, j) in cells:
        L = [(m[k] + i * S[k] + j * D[k]) % p for k in range(2 * d + 1)]
        x = lift.sqrt_form_mod_p(L, p)
        assert x is not None
        xs.append(x)
    return xs


def map_degree(xs, p, d, trials=3, k=8):
    """Size of the fibre through a random point of P^1(F_{p^k}) (generic: the separable degree)."""
    g = pari("ffgen(%d^%d, 'w)" % (p, k))
    u = pari("'u")
    best = None
    rnd = random.Random(12345)
    for _ in range(trials):
        s0 = pari.random(g)
        vals = [sum(int(c) * s0 ** e for e, c in enumerate(x)) for x in xs]
        polys = [sum(int(c) * u ** e for e, c in enumerate(x)) for x in xs]
        c0 = next(i for i, v in enumerate(vals) if v != 0)
        G = None
        for i in range(len(xs)):
            if i == c0:
                continue
            P = vals[c0] * polys[i] - vals[i] * polys[c0]
            if P == 0:
                continue
            G = P if G is None else pari.gcd(G, P)
        deg = int(pari.poldegree(G)) if G is not None else d
        # a zero of every x at infinity is not seen by the dehomogenised gcd; it never belongs to a generic fibre
        best = deg if best is None else min(best, deg)
    return best


def frobenius_composite(xs, p):
    return all(c % p == 0 or e % p == 0 for x in xs for e, c in enumerate(x))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs")
    ap.add_argument("--N", type=int, default=30)
    ap.add_argument("--out", default=None)
    ap.add_argument("--max", type=int, default=10**9, help="analyse at most this many classes per run")
    a = ap.parse_args()
    outf = open(a.out, "w") if a.out else None
    for line in open(a.runs):
        r = json.loads(line)
        nd = [c for c in r["classes"] if c["nondeg"]]
        if not nd:
            continue
        p, d = r["p"], r["d"]
        tally = {}
        for idx, c in enumerate(nd[: a.max]):
            xs = root_forms(r["cells"], d, p, (c["m"], c["S"], c["D"]))
            mu = map_degree(xs, p, d)
            frob = frobenius_composite(xs, p)
            span, _ = lift.rank_mod_p(xs, p)
            rec = {"name": r["name"], "p": p, "d": d, "index": idx, "mu": mu, "frobenius": frob,
                   "span_rank": span, "stab": c["stab"], "m": c["m"], "S": c["S"], "D": c["D"]}
            if mu == 1 and not frob:
                res = lift.analyse(r["cells"], d, p, (c["m"], c["S"], c["D"]), N=a.N)
                rec.update({k: v for k, v in res.items() if k not in ("lift_vector", "x")})
            key = (mu, frob, rec.get("rigid"), rec.get("lifts_to_precision"))
            tally[key] = tally.get(key, 0) + 1
            if outf:
                outf.write(json.dumps(rec) + "\n")
            if mu == 1:
                print(r["name"], "p=%d d=%d" % (p, d), "class", idx, {k: rec.get(k) for k in
                      ("mu", "span_rank", "tangent_dim", "gauge_rank", "rigid", "residual_min_valuation", "lifts_to_precision")}, flush=True)
        print("TALLY", r["name"], "p=%d d=%d" % (p, d), "classes", len(nd),
              {"mu=%s frob=%s rigid=%s lifts=%s" % k: v for k, v in sorted(tally.items(), key=str)}, flush=True)


if __name__ == "__main__":
    main()
