"""The six-line K3 pieces of H^2(X~_A) and their Frobenius characteristic polynomials.

For a 6-subset B of the cells, K3_B is the minimal resolution of the double plane
w^2 = prod_{c in B} l_c.  Its H^2 splits into the part invariant under the covering
involution (rank 16 + t3(B), spanned by the pull-back of a line and the exceptional
curves, all defined over Q) and the anti-invariant part H^2_- of dimension
d = 6 - t3(B), which contains the transcendental lattice.  The same H^2_- (up to
algebraic classes) is the chi_I-piece of H^2(X~_A) for every A containing I = B.

Tr(Frob_q | H^2_-) = S_B(q) = sum_{P in P^2(F_q)} chi_q(prod_{c in B} l_c(P)).
From S_B(p), S_B(p^2), S_B(p^3) and the functional equation we get the characteristic
polynomial of Frob_p on H^2_- (normalised by p), and the number of its roots that are
roots of unity; rho(K3_B over F_p-bar) = 16 + t3(B) + that number, an upper bound for
the geometric Picard number of K3_B in characteristic 0.

  python surfaces/invariants/k3pieces.py   (numpy + sympy; run with Sage's Python)
Running time: about 2 minutes.
"""
import json
import os
from itertools import combinations, product

import numpy as np
import sympy

from arrangement import CELLS, form, det3

HERE = os.path.dirname(os.path.abspath(__file__))


class Fq:
    def __init__(self, p, r):
        self.p, self.r, self.q = p, r, p ** r
        # monic irreducible polynomial of degree r: coefficients c_0..c_{r-1} (x^r = -sum c_i x^i)
        self.poly = self._irreducible()
        self.chi = self._chi_table()

    def _mulx(self, v):
        p, r = self.p, self.r
        top = v[-1]
        w = [0] + v[:-1]
        return [(w[i] - top * self.poly[i]) % p for i in range(r)]

    def _irreducible(self):
        p, r = self.p, self.r
        if r == 1:
            return [0]
        x = sympy.symbols("x")
        for coeffs in product(range(p), repeat=r):
            f = sympy.Poly(x ** r + sum(c * x ** i for i, c in enumerate(coeffs)), x, modulus=p)
            if f.is_irreducible:
                return list(coeffs)
        raise ValueError

    def _mul(self, a, b):
        p, r = self.p, self.r
        res = [0] * r
        cur = list(b)
        for i in range(r):
            if a[i]:
                res = [(x + a[i] * y) % p for x, y in zip(res, cur)]
            cur = self._mulx(cur)
        return res

    def idx(self, v):
        return sum(x * self.p ** i for i, x in enumerate(v))

    def _chi_table(self):
        p, r, q = self.p, self.r, self.q
        # find a generator by brute force; mark squares as even powers
        chi = np.zeros(q, dtype=np.int8)
        for g0 in range(1, q):
            g = [(g0 // p ** i) % p for i in range(r)]
            seen = np.zeros(q, dtype=bool)
            cur = [1] + [0] * (r - 1)
            ok = True
            for e in range(q - 1):
                j = self.idx(cur)
                if seen[j]:
                    ok = False
                    break
                seen[j] = True
                chi[j] = 1 if e % 2 == 0 else -1
                cur = self._mul(cur, g)
            if ok:
                chi[0] = 0
                return chi
        raise ValueError


def chi_values(F):
    """dict cell -> int8 array of chi(l_c(P)) over all P in P^2(F_q)."""
    p, r, q = F.p, F.r, F.q
    digits = np.array([[(a // p ** i) % p for i in range(r)] for a in range(q)], dtype=np.int64)  # q x r
    pw = np.array([p ** i for i in range(r)], dtype=np.int64)
    one = np.zeros(r, dtype=np.int64)
    one[0] = 1
    out = {}
    for c in CELLS:
        i, j = c
        # chart m = 1: (1, S, D)
        v = (one[None, None, :] + i * digits[:, None, :] + j * digits[None, :, :]) % p
        a = F.chi[(v * pw).sum(axis=2)].reshape(-1)
        # chart m = 0, S = 1: (0, 1, D)
        v2 = (i * one[None, :] + j * digits) % p
        b = F.chi[(v2 * pw).sum(axis=1)]
        # point (0, 0, 1)
        cval = F.chi[(j % p) * 1] if r >= 1 else 0
        out[c] = np.concatenate([a, b, np.array([cval], dtype=np.int8)])
    return out


def t3(B):
    return sum(1 for a, b, c in combinations(B, 3) if det3(form(a), form(b), form(c)) == 0)


def charpoly(svals, p, d):
    """Candidate normalised characteristic polynomials Q(t) = prod (t - beta) of degree d
    from the traces s_r = sum alpha^r (r = 1..R, R = len(svals) <= 3), alpha = p beta, using
    the functional equation e_(d-j) = sigma e_j, e_d = sigma = +-1.  For d <= 5 two traces
    suffice; for d = 6 three are needed unless sigma = -1."""
    t = sympy.symbols("t")
    R = len(svals)
    pw = [sympy.Rational(svals[r], p ** (r + 1)) for r in range(R)]  # power sums of beta
    e = [sympy.Integer(1)]
    for n in range(1, R + 1):  # Newton's identities
        e.append(sum((-1) ** (i - 1) * e[n - i] * pw[i - 1] for i in range(1, n + 1)) / n)
    cands = []
    for sigma in (1, -1):
        E = [None] * (d + 1)
        ok = True
        for j in range(R + 1):
            if j <= d:
                E[j] = e[j]
        for j in range(d + 1):
            if E[j] is not None:
                if E[d - j] is None:
                    E[d - j] = sigma * E[j]
                elif E[d - j] != sigma * E[j]:
                    ok = False
        for j in range(d + 1):
            if E[j] is None and 2 * j == d and sigma == -1:
                E[j] = sympy.Integer(0)
        if not ok or any(x is None for x in E):
            continue
        Q = sum((-1) ** j * E[j] * t ** (d - j) for j in range(d + 1))
        # Weil: every root on the unit circle.  Irreducible factors have simple roots,
        # so a numerical check per factor is reliable.
        _, facs = sympy.factor_list(Q, t)
        good = True
        for f, _m in facs:
            coeffs = [float(x) for x in sympy.Poly(f, t).all_coeffs()]
            if len(coeffs) > 1 and any(abs(abs(z) - 1) > 1e-7 for z in np.roots(coeffs)):
                good = False
        if good:
            cands.append(sympy.expand(Q))
    return cands


def roots_of_unity_count(Q):
    t = sympy.symbols("t")
    _, facs = sympy.factor_list(Q, t)
    n = 0
    for f, mult in facs:
        deg = sympy.degree(f, t)
        # f is (a rational multiple of) a cyclotomic polynomial iff it divides t^N - 1 for some N
        for N in range(1, 61):
            if sympy.rem(t ** N - 1, f, t) == 0:
                n += deg * mult
                break
    return n


def scan(six, results, primes, rs, only=None):
    for p in primes:
        S = {name: [] for name in six}
        for r in rs:
            F = Fq(p, r)
            vals = chi_values(F)
            for name, B in six.items():
                prod_ = np.ones_like(vals[B[0]], dtype=np.int64)
                for c in B:
                    prod_ *= vals[c]
                S[name].append(int(prod_.sum()))
        for name in six:
            if only is not None and not only(results[name]):
                continue
            d = results[name]["d"]
            cands = charpoly(S[name], p, d)
            info = {"S": S[name], "candidates": [str(Q) for Q in cands]}
            if len(cands) == 1:
                n = roots_of_unity_count(cands[0])
                info["roots_of_unity"] = int(n)
                info["rho_Fpbar"] = int(16 + results[name]["t3"] + n)
            results[name]["primes"][p] = info
        print("p =", p, "done", flush=True)


def orbit_name_map(cfg):
    m = {}
    for c in cfg["configurations"]:
        for A in c["orbit"]:
            m[frozenset(tuple(x) for x in A)] = c["name"]
    return m


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    six = {c["name"]: [tuple(x) for x in c["cells"]] for c in cfg["configurations"] if c["k"] == 6}
    results = {name: {"t3": t3(B), "d": 6 - t3(B), "primes": {}} for name, B in six.items()}
    scan(six, results, (5, 7, 11, 13), (1, 2, 3))
    # two traces suffice for d <= 5 (every type with a triple point)
    scan(six, results, (17, 19, 23, 29, 31, 37, 41, 43, 47), (1, 2), only=lambda r: r["d"] <= 5)
    for name, r in results.items():
        rhos = {p: info.get("rho_Fpbar") for p, info in r["primes"].items()}
        r["rho_upper"] = min(x for x in rhos.values() if x is not None)
        r["rho_lower_curves"] = 16 + r["t3"]
        r["supersingular_primes"] = [p for p, x in rhos.items() if x == 22]
        print(name, "t3=%d d=%d  16+t3=%d <= rho <= %d   rho(Fp-bar): %s" % (
            r["t3"], r["d"], 16 + r["t3"], r["rho_upper"],
            " ".join("%d:%s" % (p, x) for p, x in rhos.items())))
    # composition of X_A: which six-line types occur as pieces
    names = orbit_name_map(cfg)
    comp = {}
    for c in cfg["configurations"]:
        if c["k"] < 7:
            continue
        A = [tuple(x) for x in c["cells"]]
        types = sorted(names[frozenset(I)] for I in combinations(A, 6))
        eights = sorted(names[frozenset(I)] for I in combinations(A, 8)) if c["k"] >= 8 else []
        comp[c["name"]] = {"six_line_pieces": types, "eight_line_pieces": eights}
        print(c["name"], "six-line pieces:", types, "eight-line pieces:", eights)
    json.dump({"six_line_types": results, "composition": comp},
              open(os.path.join(HERE, "k3pieces.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
