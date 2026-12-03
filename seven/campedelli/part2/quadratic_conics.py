"""Classes of the census conics defined over quadratic fields (both conjugates, all Stab(A)-images), and a
cross-check of the numerical class computation (numclass.py) against the exact one (nslattice.class_of) on
every known curve over Q.  Usage: python quadratic_conics.py CONFIG   Output: quadconics_<CONFIG>.json
"""
import json
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from campedelli import SYMMETRIES, mask, form, config_name, load_configurations, admissible_structures  # noqa: E402
from nslattice import Setup, translates, t, u  # noqa: E402
from numclass import numeric_class  # noqa: E402

mp.mp.dps = 60


def sym_matrix(g):
    e1, e2 = g(1, 0), g(0, 1)
    return mp.matrix([[1, 0, 0], [0, e1[0], e2[0]], [0, e1[1], e2[1]]])


def conic_param(M, cells_tangent):
    """Quadratic parametrisation (coefficient lists in s) of the conic x^T M x = 0 from a tangency point."""
    for c in cells_tangent:
        l = mp.matrix(list(form(tuple(c))))
        adj = mp.matrix(3, 3)
        # adjugate of a symmetric 3x3
        for i in range(3):
            for j in range(3):
                minor = [[M[a, b] for b in range(3) if b != j] for a in range(3) if a != i]
                adj[j, i] = (-1) ** (i + j) * (minor[0][0] * minor[1][1] - minor[0][1] * minor[1][0])
        p = adj * l
        if max(abs(x) for x in p) > mp.mpf(10) ** -20:
            break
    Q = lambda a, b: (a.T * M * b)[0]  # noqa: E731
    assert abs(Q(p, p)) < mp.mpf(10) ** -30 * max(1, max(abs(x) for x in p)) ** 2
    w0 = mp.matrix([mp.mpf("0.3"), 1, mp.mpf("0.7")])
    w1 = mp.matrix([1, mp.mpf("-0.2"), mp.mpf("0.5")])
    Q0, Q1, Q2 = Q(w0, w0), 2 * Q(w0, w1), Q(w1, w1)
    b0, b1 = Q(p, w0), Q(p, w1)
    c2 = p * Q2 - 2 * b1 * w1
    c1 = p * Q1 - 2 * b0 * w1 - 2 * b1 * w0
    c0 = p * Q0 - 2 * b0 * w0
    return [[c2[i], c1[i], c0[i]] for i in range(3)]


def main(name):
    confs = load_configurations(7)
    A = [tuple(c) for c in confs[name]["cells"]]
    Ls = admissible_structures(A)
    census = json.load(open(os.path.join(ROOT, "search", "low-degree", "census.json")))["records"]
    stab = [g for g in SYMMETRIES if mask([g(*c) for c in A]) == mask(A)]
    conics = []
    for rec in census:
        if rec["k"] != 7 or rec["curve_type"] != "conic" or rec["curve_field"] == "Q":
            continue
        Ar = [tuple(c) for c in rec["cells"]]
        if config_name(Ar) != name:
            continue
        g0 = next(g for g in SYMMETRIES if mask([g(*c) for c in Ar]) == mask(A))
        dsq = int(rec["sqrt_d"])
        for sgn in (1, -1):
            rt = sgn * mp.sqrt(mp.mpc(dsq))
            M = mp.matrix(3, 3)
            for k, (a, b) in enumerate(rec["conic_matrix_exact"]):
                M[k // 3, k % 3] = mp.mpf(sp.Rational(a)) + mp.mpf(sp.Rational(b)) * rt
            G = sym_matrix(g0)
            Gi = G ** -1
            Mc = Gi.T * M * Gi
            tang = [list(g0(*c)) for c in rec["tangent_cells_all_nine"]]
            for gi, g in enumerate(stab):
                H = sym_matrix(g)
                Hi = H ** -1
                Mg = Hi.T * Mc * Hi
                tg = [list(g(*c)) for c in tang]
                conics.append({"name": f"conic over Q(sqrt {dsq}) [{'+' if sgn > 0 else '-'}] image {gi}",
                               "M": Mg, "tangent": tg})
    out = []
    for li, s in enumerate(Ls):
        S = Setup(A, s["lines"])
        cl = []
        for cv in conics:
            F = conic_param(cv["M"], cv["tangent"])
            m, d, n = numeric_class(S, F, 2)
            nn = [int(mp.nint(x.real)) if hasattr(x, "real") else int(mp.nint(x)) for x in n]
            assert all(abs(x - y) < mp.mpf(10) ** -20 for x, y in zip(n, nn))
            dd = int(mp.nint(d))
            pa = (dd * dd + 2 * dd + 4 - sum(x * x for x in nn)) / 4
            cl.append({"name": cv["name"], "m": m, "d": dd, "n": nn, "pa": pa})
        out.append({"L": li, "classes": cl})
        print(name, "L", li, [(c["d"], c["pa"]) for c in cl], flush=True)
    # cross-check numeric vs exact on the known curves over Q (first two labellings)
    known = json.load(open(os.path.join(HERE, f"known_{name}.json")))
    agree = disagree = 0
    for rec in known[:2]:
        S = Setup(A, Ls[rec["L"]]["lines"])
        for c in rec["classes"]:
            if c.get("m") is None or c.get("cell") is not None or "F" not in c:
                continue
            Fs = [sp.sympify(x, locals={"t": t, "u": u}) for x in c["F"]]
            e = max(sp.Poly(f, t, u).total_degree() for f in Fs)
            coeffs = []
            for f in Fs:
                P = sp.Poly(f.subs(u, 1), t)
                cf = [P.coeff_monomial(t ** k) for k in range(e, -1, -1)]
                coeffs.append([mp.mpc(sp.Rational(x)) for x in cf])
            m, d, n = numeric_class(S, coeffs, e)
            nn = [int(mp.nint(x.real)) for x in n]
            exact = [int(sp.Rational(x)) for x in c["n"]]
            if tuple(nn) in [tuple(int(y) for y in v) for v in translates(S, exact)] and m == c["m"]:
                agree += 1
            else:
                disagree += 1
                print("DISAGREE", c["name"], nn, exact, flush=True)
    print(f"{name}: numeric vs exact on known curves over Q (two labellings): agree {agree}, disagree {disagree}")
    json.dump({"classes": out, "crosscheck": {"agree": agree, "disagree": disagree}},
              open(os.path.join(HERE, f"quadconics_{name}.json"), "w"), indent=0, default=str)


if __name__ == "__main__":
    main(sys.argv[1])
