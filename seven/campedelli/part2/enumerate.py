"""PART2 section 3: candidate classes of curves of geometric genus <= 1 on S~_A^L.

For d = K.C = 1..DMAX and arithmetic genus p_a = 0..PMAX, enumerate all x = (d; n) with
  |n|^2 = d^2 + 2d + 4 - 4 p_a,
  n_T >= 0 on the node roots (x.E_i >= 0 for a curve other than E_i),
  parity: the number of odd n_T is 0 or 4 if d is even, 3 or 7 if d is odd (integrality of x^2 and
  K characteristic; a superset of the true lattice, whatever its glue),
  x.C' >= 0 for every known irreducible curve C' (all translates) with x != [C'] (known_<A>.json),
  a plane realisation: some m in {1, 2, 4, 8} with e = 2d/m a positive integer, mu_i = 2 n_E / m integers
  in [0, e], and the non-zero r-coordinates contained in a subgroup of characters of order 8/m.
Every surviving class is reported with its possible (m, e, mu) and whether it is the class of a known curve.
Usage: python enumerate.py CONFIG DMAX PMAX     Output: cand_<CONFIG>_d<DMAX>_p<PMAX>.json
"""
import itertools
import json
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from campedelli import mask, cells_of, load_configurations, admissible_structures  # noqa: E402
from nslattice import Setup, translates  # noqa: E402


def vectors_of_norm(N, dim=7):
    """All integer vectors of squared norm N (numpy array)."""
    out = []
    r = int(N ** 0.5)

    def rec(prefix, rem, k):
        if k == 0:
            if rem == 0:
                out.append(prefix)
            return
        lim = int(rem ** 0.5)
        for v in range(-lim, lim + 1):
            if v * v <= rem:
                rec(prefix + [v], rem - v * v, k - 1)
    rec([], N, dim)
    return np.array(out, dtype=np.int64) if out else np.zeros((0, dim), dtype=np.int64)


def decide(name, real):
    """Decision for an unknown candidate class from its plane realisations (PART2 section 3.2)."""
    open_ = []
    for r in real:
        m, e = r["m"], r["e"]
        if e <= 2:
            continue  # lines and conics: the census is complete; the class is not among the known ones
        if e == 3:
            continue  # no curve of genus <= 1 over a plane cubic (branch census, refereed)
        if e == 4 and m == 1 and name != "7g":
            continue  # genus 0: no conic of P^6 on X_A maps birationally onto a quartic; genus 1: no
            #           elliptic quartic with B = 0 except Phi on 7g (census Theorem Q, refereed)
        open_.append(f"(m={m}, e={e})")
    return "not effective" if not open_ else "open: " + ", ".join(sorted(set(open_)))


def main(name, dmax, pmax):
    confs = load_configurations(7)
    A = [tuple(c) for c in confs[name]["cells"]]
    known = json.load(open(os.path.join(HERE, f"known_{name}.json")))
    Ls = admissible_structures(A)
    result = []
    cache = {}
    for rec_ in known:
        li = rec_["L"]
        S = Setup(A, Ls[li]["lines"])
        isE = np.array([S.root[T][0] == "E" for T in S.order])
        # character subgroups: index sets of r-roots allowed to be non-zero for each m
        Tlist = S.order
        lines3 = []  # character lines {T1, T2, T1^T2}
        for a, b in itertools.combinations(range(7), 2):
            c = Tlist.index(Tlist[a] ^ Tlist[b])
            lines3.append(frozenset((a, b, c)))
        lines3 = set(lines3)
        # subgroups of G' of each order, as sets of cells c (the element lambda_c); identity omitted
        lab = {}
        for c in S.A:
            lab[c] = mask([c])
        fano = [cells_of(l) for l in sorted(S.lines)]
        subgroups = {1: [frozenset()], 8: [frozenset(S.A)], 2: [frozenset([c]) for c in S.A],
                     4: [frozenset(l) for l in fano]}
        kd, kn = [], []
        names = []
        for c in rec_["classes"]:
            d0 = sp.Rational(c["d"])
            n0 = [sp.Rational(x) for x in c["n"]]
            for nt in translates(S, n0):
                kd.append(float(d0))
                kn.append([float(x) for x in nt])
                names.append(c["name"])
        qpath = os.path.join(HERE, f"quadconics_{name}.json")
        if os.path.exists(qpath):
            q = json.load(open(qpath))["classes"][li]["classes"]
            for c in q:
                for nt in translates(S, [sp.Integer(x) for x in c["n"]]):
                    kd.append(float(c["d"]))
                    kn.append([float(x) for x in nt])
                    names.append(c["name"])
        kd = np.array(kd)
        kn = np.array(kn)
        known_set = {(round(2 * a), tuple(round(2 * y) for y in b)) for a, b in zip(kd, kn)}
        cands = []
        for d in range(1, dmax + 1):
            for p in range(0, pmax + 1):
                Nn = d * d + 2 * d + 4 - 4 * p
                if Nn < 0:
                    continue
                if Nn not in cache:
                    cache[Nn] = vectors_of_norm(Nn)
                V = cache[Nn]
                if len(V) == 0:
                    continue
                odd = (V % 2 != 0).sum(axis=1)
                ok = np.isin(odd, [0, 4]) if d % 2 == 0 else np.isin(odd, [3, 7])
                ok &= np.all((V >= 0) | ~isE, axis=1)
                V = V[ok]
                # positivity against known curves: x.C' = d d'/2 - n.n'/2 >= 0
                if len(V):
                    prod = d * kd[None, :] / 2 - (V @ kn.T) / 2   # shape (nV, nknown)
                    neg = prod < -1e-9
                    for i in range(len(V)):
                        key = (2 * d, tuple(2 * int(x) for x in V[i]))
                        isknown = key in known_set
                        if neg[i].any():
                            # allowed only if every negative pairing is with a curve of the same class
                            same = [j for j in np.nonzero(neg[i])[0]
                                    if abs(kd[j] - d) < 1e-9 and np.allclose(kn[j], V[i])]
                            if len(same) != neg[i].sum():
                                continue
                        n = [int(x) for x in V[i]]
                        real = []
                        for m in (1, 2, 4, 8):
                            if (2 * d) % m:
                                continue
                            e = 2 * d // m
                            mus = []
                            good = True
                            for k in range(7):
                                if isE[k]:
                                    if (2 * n[k]) % m:
                                        good = False
                                        break
                                    mu = 2 * n[k] // m
                                    if mu > e:
                                        good = False
                                        break
                                    mus.append(mu)
                            if not good:
                                continue
                            nz = frozenset(k for k in range(7) if not isE[k] and n[k] != 0)
                            # stabilisers of order m whose annihilator contains the non-zero r-coordinates,
                            # with C.gC >= 0 for every translate gC != C (g = lambda_c runs over G' - 1;
                            # chi_T(lambda_c) = -1 iff c in T)
                            x2 = sp.Rational(d * d - Nn, 2)
                            stabs = []
                            for sub in subgroups[m]:
                                ann = {k for k in range(7) if all(not (Tlist[k] & mask([c])) for c in sub)}
                                if not nz <= ann:
                                    continue
                                okg = True
                                for c in S.A:
                                    if c in sub:
                                        continue
                                    flip = sum(n[k] ** 2 for k in range(7) if not isE[k] and (Tlist[k] & mask([c])))
                                    if x2 + flip < 0:
                                        okg = False
                                        break
                                if okg:
                                    stabs.append(sorted(sub))
                            if not stabs:
                                continue
                            real.append({"m": m, "e": e, "mu": mus, "stabilisers": stabs})
                        if not real and not isknown:
                            continue
                        decision = decide(name, real) if not isknown else "known curve"
                        cands.append({"d": d, "pa": p, "n": n, "known": isknown, "decision": decision,
                                      "known_names": sorted({names[j] for j in range(len(names))
                                                             if abs(kd[j] - d) < 1e-9 and np.allclose(kn[j], n)}),
                                      "realisations": real, "self": (d * d - Nn) // 2})
        nk = sum(1 for c in cands if c["known"])
        nopen = sum(1 for c in cands if c["decision"].startswith("open"))
        print(f"{name} L{li}: candidates {len(cands)} (known {nk}, open {nopen}); unknown by (d, p_a): "
              + " ".join(f"{d},{p}:{sum(1 for c in cands if c['d'] == d and c['pa'] == p and not c['known'])}"
                         for d in range(1, dmax + 1) for p in range(pmax + 1)), flush=True)
        result.append({"L": li, "order": rec_["order"], "roots": rec_["roots"], "candidates": cands})
    json.dump(result, open(os.path.join(HERE, f"cand_{name}_d{dmax}_p{pmax}.json"), "w"))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
