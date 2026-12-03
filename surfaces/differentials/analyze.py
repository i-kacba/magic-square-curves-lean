"""Lift the solutions of one (configuration, character, m) to Q and describe them.

For the space of chi_T-eigen symmetric m-differentials regular on X_A minus the nodes (the line conditions only),
compute a basis modulo two primes, reconstruct it over Q (canonical echelon basis, CRT + rational
reconstruction), verify the line conditions exactly over Q, and report for each triple point of A the order of
the generic member along the exceptional curves (negative = pole), from the exact (R1) chart.

Usage: python3 -B analyze.py 7a "T cells as i,j;i,j" m [out.json]     e.g.  analyze.py 7a "" 4
"""
import json
import sys

import flint
import numpy as np
import sympy as sp

from symdiff import (CELLS, Problem, basis, bounds, degree_a, grid_lines, load_configurations, nullspace_mod,
                     pole_orders, rows_from)

PRIMES = [268435399, 268435367]


def echelon_kernel(prob, A, T, m, p):
    n = len(prob.mons)
    rows = [rows_from(C, bounds(ch, A, T, m)) for ch, C in zip(prob.charts, prob.coeffs) if ch.kind == "line"]
    Ml = np.concatenate(rows, axis=0)
    M = flint.nmod_mat(Ml.shape[0], n, [int(v) for v in Ml.flatten()], p)
    R, rank = M.rref()
    piv = []
    r = 0
    for j in range(n):
        if r < rank and int(R[r, j]) == 1 and all(int(R[r, jj]) == 0 for jj in range(j)):
            piv.append(j)
            r += 1
    free = [j for j in range(n) if j not in piv]
    # kernel basis: for each free column f, x_f = 1, x_piv[i] = -R[i, f]
    K = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for i, pj in enumerate(piv):
            v[pj] = (-int(R[i, f])) % p
        K.append(v)
    return free, K


def ratrecon(a, mod):
    """Rational reconstruction of a mod `mod` with |num|, den <= sqrt(mod/2)."""
    a %= mod
    bound = int((mod // 2) ** 0.5)
    r0, r1, s0, s1 = mod, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return sp.Rational(r1, s1) if s1 > 0 else sp.Rational(-r1, -s1)


def lift(A, T, m):
    a = degree_a(A, T, m)
    sols = []
    for p in PRIMES:
        prob = Problem(A, m, a, p)
        free, K = echelon_kernel(prob, A, T, m, p)
        sols.append((free, K, prob.mons))
    (f1, K1, mons), (f2, K2, _) = sols
    assert f1 == f2, "different pivots modulo the two primes"
    mod = PRIMES[0] * PRIMES[1]
    out = []
    for v1, v2 in zip(K1, K2):
        vec = []
        for x1, x2 in zip(v1, v2):
            # CRT
            t = (x2 - x1) * pow(PRIMES[0], -1, PRIMES[1]) % PRIMES[1]
            x = x1 + PRIMES[0] * t
            q = ratrecon(x, mod)
            assert q is not None
            vec.append(q)
        out.append(vec)
    return a, mons, out


def poly_of(vec, mons):
    x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
    return sp.Add(*[c * x0**al[0] * x1**al[1] * x2**al[2] * w0**be[0] * w1**be[1] * w2**be[2]
                    for c, (al, be) in zip(vec, mons) if c != 0])


def exact_checks(N, A, T, m):
    """Exact line conditions and node orders for the differential prod_T z_c * N / prod l_c^{P_c}."""
    x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
    P = pole_orders(A, T, m)
    f, s, df, ds, t, dt = sp.symbols("f s df ds t dt")
    res = {"lines": {}, "nodes": {}}
    for c in sorted(A):
        lc = (1, c[0], c[1])
        cand = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 2), (3, -1, 1)]
        for L0 in cand:
            for S0 in cand:
                Mx = sp.Matrix([L0, lc, S0])
                if Mx.det() != 0:
                    break
            if Mx.det() != 0:
                break
        xp = list(Mx.inv() * sp.Matrix([1, f, s]))
        dxp = [sp.diff(e, f) * df + sp.diff(e, s) * ds for e in xp]
        w = [xp[1] * dxp[2] - xp[2] * dxp[1], xp[2] * dxp[0] - xp[0] * dxp[2], xp[0] * dxp[1] - xp[1] * dxp[0]]
        Ns = sp.expand(N.subs({x0: xp[0], x1: xp[1], x2: xp[2], w0: w[0], w1: w[1], w2: w[2]}, simultaneous=True))
        Pl = sp.Poly(Ns, df, ds)
        ok = True
        for j in range(m + 1):
            cf = sp.expand(Pl.coeff_monomial(df**j * ds ** (m - j)))
            need = P[c] - ((j + 1) // 2 if c in T else j // 2)
            if cf != 0:
                o = min(mo[0] for mo in sp.Poly(cf, f, s).monoms())
                ok &= o >= need
        res["lines"][str(c)] = ok
    for (Pc, Mc, Qc) in grid_lines():
        if not all(c in A for c in (Pc, Mc, Qc)):
            continue
        c0 = next(c for c in sorted(A) if c not in (Pc, Mc, Qc))
        Mx = sp.Matrix([[1, c0[0], c0[1]], [1, Pc[0], Pc[1]], [1, Qc[0], Qc[1]]])
        xp = list(Mx.inv() * sp.Matrix([1, t**2, t**2 * s**2]))
        dxp = [sp.diff(e, t) * dt + sp.diff(e, s) * ds for e in xp]
        w = [xp[1] * dxp[2] - xp[2] * dxp[1], xp[2] * dxp[0] - xp[0] * dxp[2], xp[0] * dxp[1] - xp[1] * dxp[0]]
        Ns = sp.expand(N.subs({x0: xp[0], x1: xp[1], x2: xp[2], w0: w[0], w1: w[1], w2: w[2]}, simultaneous=True))
        Pl = sp.Poly(Ns, dt, ds)
        e = P[Pc] + P[Mc] + P[Qc]
        shift = len(set(T) & {Pc, Mc, Qc})
        orders = []
        for k in range(m + 1):
            cf = sp.expand(Pl.coeff_monomial(dt ** (m - k) * ds**k))
            if cf == 0:
                orders.append(None)
            else:
                orders.append(min(mo[0] for mo in sp.Poly(cf, t, s).monoms()) - 2 * e + shift)
        val = min(o for o in orders if o is not None)
        x0pt = list(Mx.inv() * sp.Matrix([1, 0, 0]))
        res["nodes"][str((Pc, Mc, Qc))] = {"point": [str(v) for v in x0pt], "t_orders": orders, "order_along_E": val}
    return res


if __name__ == "__main__":
    name = sys.argv[1]
    T = tuple(sorted(tuple(int(u) for u in cc.split(",")) for cc in sys.argv[2].split(";") if cc))
    m = int(sys.argv[3])
    conf = load_configurations()
    conf["9a"] = list(CELLS)
    A = conf[name]
    a, mons, vecs = lift(A, T, m)
    print(f"{name} T={T} m={m}: a={a}, unknowns {len(mons)}, solutions off the nodes: {len(vecs)}")
    rng = np.random.default_rng(1)
    report = {"config": name, "T": [list(c) for c in T], "m": m, "a": a, "solutions": []}
    for i, vec in enumerate(vecs):
        N = poly_of(vec, mons)
        chk = exact_checks(N, A, T, m)
        print(f"  solution {i}: {len(N.as_ordered_terms())} terms; lines ok: {all(chk['lines'].values())}; "
              f"orders along E per triple point: {[(k, v['order_along_E']) for k, v in chk['nodes'].items()]}")
        report["solutions"].append({"N": str(N), "checks": chk})
    if len(sys.argv) > 4:
        with open(sys.argv[4], "w") as fh:
            json.dump(report, fh, indent=1)
