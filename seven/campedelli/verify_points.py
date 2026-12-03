"""Independent check of Theorem 1 (Chevalley-Weil) and of the twists in reconcile.json at actual rational points.

(a) For every record of reconcile.json, evaluate its parametrisation at coprime (t, u) with |t|, |u| <= TU,
    compute the square classes d_c = l_c(P) (c in A) from the integers, and for every admissible Fano
    structure L test whether P lies on S_A^L(Q) (all products over complements of Fano lines are squares).
    For such points check: the twist delta(P) only involves -1, 2, 3; the prime 3 only on a broken
    diagonal of A that is a Fano line of L; and delta(P) equals the twist predicted in reconcile.json.
(b) The same theorem on all primitive points (m : S : D) of P^2(Q) with max |coordinate| <= HMAX lying on
    some S_A^L(Q), all eight configurations, all L (numpy; exact squarefree table).
Run from the repository root:  .venv/bin/python seven/campedelli/verify_points.py [TU] [HMAX]
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campedelli import (CELLS, mask, cells_of, load_configurations, admissible_structures,  # noqa: E402
                        W_of, BROKEN_DIAGONALS)
from reconcile import census_curves, quotient_curves, carlson_curves  # noqa: E402
from curvetwist import t, u  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def sqfree_int(n):
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


def primeset(s):
    out = set()
    if s < 0:
        out.add(-1)
    out |= set(sp.factorint(abs(s)).keys())
    return out


def classes_at(A, P, cell_line=None):
    vals = {c: P[0] + c[0] * P[1] + c[1] * P[2] for c in A}
    return vals


def on_SL(A, vals, lines):
    """P on S_A^L(Q): every product over a complement of a Fano line (with a non-zero value) is a square."""
    full = mask(A)
    for l in lines:
        T = full ^ l
        prod = 1
        zero = False
        for c in cells_of(T):
            if vals[c] == 0:
                zero = True
            prod *= vals[c]
        if zero:
            continue
        if prod < 0 or math.isqrt(prod) ** 2 != prod:
            return False
    return True


def twist_of(A, vals):
    """delta(P) normalised: d_c = squarefree(l_c(P) * l_{c0}(P)) with c0 the first cell with non-zero value."""
    c0 = next(c for c in A if vals[c] != 0)
    return {c: (sqfree_int(vals[c] * vals[c0]) if vals[c] != 0 else 0) for c in A}


def same_twist(d1, d2, A):
    """Compare two normalisations of the same class vector (mod diagonal)."""
    cs = [c for c in A if d1[c] != 0 and d2[c] != 0]
    r = sqfree_int(d1[cs[0]] * d2[cs[0]])
    return all(sqfree_int(d1[c] * d2[c]) == r for c in cs)


def part_a(TU):
    recs = json.load(open(os.path.join(HERE, "reconcile.json")))
    curves = census_curves() + quotient_curves() + carlson_curves()
    # index curves by (equation, A)
    idx = {}
    for cv in curves:
        idx.setdefault((str(cv["equation"]), tuple(map(tuple, cv["A"]))), cv)
    n_pts = n_on = n_ok = 0
    bad = []
    nondeg = {}
    for e in recs:
        cv = idx[(str(e["equation"]), tuple(map(tuple, e["A"])))]
        A = [tuple(c) for c in e["A"]]
        Ls = admissible_structures(A)
        F = [sp.lambdify((t, u), f) for f in cv["F"]]
        pred = {}
        for s, x in zip(Ls, e["per_L"]):
            assert [f"{{{','.join(f'({a},{b})' for a, b in cells_of(l))}}}" for l in sorted(s["lines"])] == x["lines"]
            if "delta" in x:
                pred[s["lines"]] = {tuple(map(int, k.strip("()").split(","))): v for k, v in x["delta"].items()}
        for tt in range(-TU, TU + 1):
            for uu in range(0, TU + 1):
                if math.gcd(tt, uu) != 1 or (uu == 0 and tt != 1):
                    continue
                P = [int(f(tt, uu)) for f in F]
                g = math.gcd(math.gcd(P[0], P[1]), P[2])
                if g == 0:
                    continue
                P = [x // g for x in P]
                vals = classes_at(A, P)
                if sum(1 for c in A if vals[c] == 0) > 1:
                    continue  # crossing points: skip
                n_pts += 1
                for s in Ls:
                    if not on_SL(A, vals, s["lines"]):
                        continue
                    n_on += 1
                    d = twist_of(A, vals)
                    primes = set().union(*(primeset(v) for v in d.values() if v != 0))
                    ok = primes <= {-1, 2, 3}
                    # 3 only on a broken diagonal that is a Fano line of L
                    supp3 = [c for c in A if d[c] != 0 and d[c] % 3 == 0]
                    if supp3:
                        m3 = mask(supp3)
                        full = mask([c for c in A if d[c] != 0])
                        cands = [mask(b) & full for b in BROKEN_DIAGONALS if mask(b) in s["lines"]]
                        ok = ok and any(m3 == b or m3 == (full ^ b) for b in cands)
                    if s["lines"] in pred and all(vals[c] != 0 for c in A):
                        ok = ok and same_twist(d, pred[s["lines"]], A)
                    allv = [P[0] + i * P[1] + j * P[2] for (i, j) in CELLS]
                    if 0 not in allv and len(set(allv)) == 9:
                        nondeg.setdefault((e["config"], e["curve"], str(e["equation"])), set()).add(
                            tuple(sorted(d.items())))
                    if ok:
                        n_ok += 1
                    else:
                        bad.append((e["config"], e["equation"], P, s["lines"], d))
    print(f"(a) curve points tested: {n_pts}; (point, L) with P on S_A^L(Q): {n_on}; consistent: {n_ok}; failures: {len(bad)}")
    for b in bad[:10]:
        print("   FAIL", b)
    for k, v in sorted(nondeg.items()):
        print("   non-degenerate points on S^L(Q) along", k, "twists:", [dict(x) for x in sorted(v)])
    return not bad


def sqfree_table(M):
    """Squarefree part s(n) for |n| <= M (s(0) = 0), as numpy int64 array indexed by n + M."""
    spf = np.zeros(M + 1, dtype=np.int64)
    s = np.ones(M + 1, dtype=np.int64)
    n = np.arange(M + 1)
    rem = n.copy()
    for p in sp.primerange(2, M + 1):
        e = np.zeros(M + 1, dtype=np.int64)
        k = p
        while k <= M:
            e[k::k] += 1
            k *= p
        odd = (e % 2 == 1)
        s[odd] *= p
    s[0] = 0
    full = np.concatenate([-s[:0:-1], s])
    return full


def part_b(HMAX):
    confs = load_configurations(7)
    M = 3 * HMAX
    sq = sqfree_table(M)
    rng = np.random.default_rng(12345)
    # random F_2-linear hash of square classes: h(s) = XOR of hash(prime) over primes of s (and -1)
    primes = list(sp.primerange(2, M + 1))
    ph = {p: int(rng.integers(1, 2**62)) for p in primes}
    ph[-1] = int(rng.integers(1, 2**62))
    hval = np.zeros(2 * M + 1, dtype=np.uint64)
    for n in range(-M, M + 1):
        if n == 0:
            continue
        s = int(sq[n + M])
        h = ph[-1] if s < 0 else 0
        for p in sp.factorint(abs(s)):
            h ^= ph[p]
        hval[n + M] = np.uint64(h)
    rng_coords = np.arange(-HMAX, HMAX + 1)
    report = {}
    total_fail = 0
    for name in sorted(confs):
        A = [tuple(c) for c in confs[name]["cells"]]
        Ls = admissible_structures(A)
        hits = {}
        for m in range(0, HMAX + 1):
            Sg, Dg = np.meshgrid(rng_coords, rng_coords, indexing="ij")
            Sg = Sg.ravel(); Dg = Dg.ravel()
            mm = np.full_like(Sg, m)
            # primitive representatives, one per projective point: m > 0, or m = 0 and (S > 0 or S = 0, D = 1)
            g = np.gcd(np.gcd(mm, Sg), Dg)
            keep = (g == 1)
            if m == 0:
                keep &= (Sg > 0) | ((Sg == 0) & (Dg == 1))
            Sg = Sg[keep]; Dg = Dg[keep]; mm = mm[keep]
            vals = np.stack([mm + c[0] * Sg + c[1] * Dg for c in A], axis=1)
            nz = np.all(vals != 0, axis=1)
            vals = vals[nz]; Sg = Sg[nz]; Dg = Dg[nz]; mm = mm[nz]
            H = hval[vals + M]
            for li, s in enumerate(Ls):
                okL = np.ones(len(vals), dtype=bool)
                full = mask(A)
                for l in s["lines"]:
                    T = [A.index(c) for c in cells_of(full ^ l)]
                    x = H[:, T[0]] ^ H[:, T[1]] ^ H[:, T[2]] ^ H[:, T[3]]
                    okL &= (x == 0)
                for k in np.nonzero(okL)[0]:
                    P = (int(mm[k]), int(Sg[k]), int(Dg[k]))
                    v = {c: P[0] + c[0] * P[1] + c[1] * P[2] for c in A}
                    if not on_SL(A, v, s["lines"]):
                        continue  # hash collision (never expected)
                    d = twist_of(A, v)
                    primes_d = set().union(*(primeset(x) for x in d.values()))
                    supp3 = [c for c in A if d[c] % 3 == 0]
                    ok = primes_d <= {-1, 2, 3}
                    if supp3:
                        m3 = mask(supp3)
                        ok = ok and any(m3 == mask(b) or m3 == (full ^ mask(b)) for b in BROKEN_DIAGONALS
                                        if mask(b) in s["lines"])
                    if not ok:
                        total_fail += 1
                        print("FAIL", name, P, d)
                    key = tuple(sorted(d.items()))
                    allv = [P[0] + i * P[1] + j * P[2] for (i, j) in CELLS]
                    nondeg = 0 not in allv and len(set(allv)) == 9
                    hits.setdefault(li, {}).setdefault(key, []).append(list(P) + [int(nondeg)])
        report[name] = hits
        npts = sum(len(v) for h in hits.values() for v in h.values())
        nnd = sum(1 for h in hits.values() for v in h.values() for P in v if P[3])
        print(f"(b) {name}: points of S_A^L(Q) found (summed over {len(Ls)} L): {npts}; distinct (L, twist): "
              f"{sum(len(h) for h in hits.values())}; non-degenerate points: {nnd}")
    print(f"(b) failures of Theorem 1: {total_fail}")
    out = {name: {str(li): {json.dumps([[list(c), v] for c, v in key]): pts[:20] for key, pts in h.items()}
                  for li, h in hits.items()} for name, hits in report.items()}
    with open(os.path.join(HERE, "points_SL.json"), "w") as f:
        json.dump({"HMAX": HMAX, "hits": out}, f)
    return total_fail == 0


if __name__ == "__main__":
    TU = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    HMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    a = part_a(TU)
    b = part_b(HMAX)
    print("ALL OK" if a and b else "FAILURES")
