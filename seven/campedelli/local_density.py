"""Local densities of the locally soluble twists (NUMERICS: Monte Carlo, not exact).

For v = infinity, 2, 3: draw random points P of P^2(Q_v) (uniform on the unit sphere for v = infinity;
uniform primitive vectors of Z_p^3 truncated mod p^K for v = p) and record the class vector of the seven
cell values modulo the diagonal.  The density of a twist d at v is the fraction of samples with class
vector d.  The product over v = infinity, 2, 3 is a rough local weight of d (for p >= 5 every unit twist has
nearly the same density).  Used only to compare the trivial twist with the twists carrying the known curves.
Run (repository root): .venv/bin/python seven/campedelli/local_density.py [NSAMPLES]   (seed 1)
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def classes_p(vals, p, K):
    """Square classes mod diagonal-free encoding: (v mod 2, unit class) -> small int; vals int64 arrays."""
    v = np.zeros_like(vals)
    u = vals.copy()
    for _ in range(K):
        m = (u % p == 0) & (u != 0)
        v += m
        u = np.where(m, u // p, u)
    if p == 2:
        uc = u % 8           # 1, 3, 5, 7
        return (v % 2) * 8 + uc
    leg = np.where((u % 3) == 1, 0, 1)
    return (v % 2) * 2 + leg


def main(n):
    rng = np.random.default_rng(1)
    tw = json.load(open(os.path.join(HERE, "twists.json")))
    out = {}
    for name in sorted(tw):
        A = [tuple(c) for c in tw[name]["A"]]
        sol = [r for r in tw[name]["rows"] if r["soluble"]]
        dens = {}
        # infinity
        X = rng.normal(size=(n, 3))
        vals = np.stack([X[:, 0] + i * X[:, 1] + j * X[:, 2] for (i, j) in A], axis=1)
        sg = np.sign(vals) * np.sign(vals[:, :1])
        for p, K in ((2, 40), (3, 25)):
            pass
        res = {}
        for r in sol:
            d = np.array(r["d"])
            res[tuple(r["d"])] = {"inf": float(np.mean(np.all(sg == np.sign(d) * np.sign(d[0]), axis=1)))}
        for p, K in ((2, 40), (3, 25)):
            M = p ** K
            Y = rng.integers(0, M, size=(n, 3), dtype=np.int64)
            prim = np.any(Y % p != 0, axis=1)
            Y = Y[prim]
            vals = np.stack([Y[:, 0] + i * Y[:, 1] + j * Y[:, 2] for (i, j) in A], axis=1)
            ok = np.all(vals != 0, axis=1)
            vals = vals[ok]
            C = classes_p(vals, p, K)
            # normalise mod diagonal: multiply every class by the first one (group law on encodings)
            def mul(a, b):
                if p == 2:
                    va, ua = a // 8, a % 8
                    vb, ub = b // 8, b % 8
                    return ((va + vb) % 2) * 8 + (ua * ub) % 8
                return ((a // 2 + b // 2) % 2) * 2 + ((a % 2) ^ (b % 2))
            Cn = mul(C, C[:, :1])
            for r in sol:
                d = r["d"]
                dc = np.array([classes_p(np.array([x], dtype=np.int64), p, 5)[0] for x in d])
                dn = mul(dc, dc[0])
                res[tuple(d)][str(p)] = float(np.mean(np.all(Cn == dn, axis=1)))
        rows = []
        for d, v in res.items():
            w = v["inf"] * v["2"] * v["3"]
            rows.append({"d": list(d), **v, "weight": w})
        rows.sort(key=lambda r: -r["weight"])
        out[name] = rows
        triv = next(r for r in rows if all(x == 1 for x in r["d"]))
        rank = 1 + sum(1 for r in rows if r["weight"] > triv["weight"])
        print(f"{name}: trivial twist densities inf {triv['inf']:.4f}, 2-adic {triv['2']:.5f}, 3-adic {triv['3']:.4f}, "
              f"weight {triv['weight']:.2e}; rank {rank} of {len(rows)} soluble twists by weight; "
              f"max weight {rows[0]['weight']:.2e} at d = {rows[0]['d']}")
    json.dump({"n": n, "seed": 1, "densities": out}, open(os.path.join(HERE, "local_density.json"), "w"), indent=0)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 400000)
