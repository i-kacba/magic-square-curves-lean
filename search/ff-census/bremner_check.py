"""Validation (b): Bremner's degree-8 family of six-square magic squares (Acta Arith. 99 (2001),
equations (9)-(10), category II) must appear in the root-degree-4 census of configuration 6k.

Bremner's square layout (a+c, -a-b+c, b+c / ...) is ours with (c, a, b) = (m, S, D). In category II
the diagonal cells (1,0), (0,0), (-1,0) are released and the six off-diagonal entries are squares of
the quartics below. The script
  1. checks exactly that the square is magic, that the six entries are the stated squares, and that
     the nine cell forms are non-zero and pairwise non-proportional;
  2. for each prime p, homogenises (m, S, D) in (mu, nu), reduces mod p, decides whether this chart is
     good (non-degenerate reduction) and computes the canonical form of the class under
     PGL_2(F_p), square scalings and the board symmetries preserving A (an implementation
     independent of census.cpp);
  3. compares it with the classes printed by the census (file given on the command line).
Usage: python bremner_check.py CENSUS_RUNS.jsonl
"""
import itertools
import json
import sys

import sympy as sp

mu, nu = sp.symbols("mu nu")

# Bremner II (9)-(10), entries as polynomials in mu
R = {
    (0, 1): (1 + 4 * mu**2 + 12 * mu**3 - 9 * mu**4) ** 2,
    (0, 2): (1 - 2 * mu + 2 * mu**2 + 6 * mu**3 + 9 * mu**4) ** 2,
    (1, 0): (1 - 4 * mu - 4 * mu**2 - 9 * mu**4) ** 2,
    (1, 2): (1 + 4 * mu - 4 * mu**2 - 9 * mu**4) ** 2,
    (2, 0): (1 + 2 * mu + 2 * mu**2 - 6 * mu**3 + 9 * mu**4) ** 2,
    (2, 1): (1 + 4 * mu**2 - 12 * mu**3 - 9 * mu**4) ** 2,
    (0, 0): 1 + 4 * mu + 8 * mu**2 - 28 * mu**3 - 2 * mu**4 - 84 * mu**5 + 72 * mu**6 + 108 * mu**7 + 81 * mu**8,
    (1, 1): (1 + mu**2) * (1 + 9 * mu**2) * (1 - 2 * mu**2 + 9 * mu**4),
    (2, 2): 1 - 4 * mu + 8 * mu**2 + 28 * mu**3 - 2 * mu**4 + 84 * mu**5 + 72 * mu**6 - 108 * mu**7 + 81 * mu**8,
}
# board position -> cell (i, j) in our layout
POS = {(0, 0): (1, 0), (0, 1): (-1, -1), (0, 2): (0, 1), (1, 0): (-1, 1), (1, 1): (0, 0),
       (1, 2): (1, -1), (2, 0): (0, -1), (2, 1): (1, 1), (2, 2): (-1, 0)}
CELLS9 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
A6k = [c for c in CELLS9 if c not in [(1, 0), (0, 0), (-1, 0)]]


def exact_checks():
    lines = [[(r, 0), (r, 1), (r, 2)] for r in range(3)] + [[(0, c), (1, c), (2, c)] for c in range(3)] \
        + [[(0, 0), (1, 1), (2, 2)], [(0, 2), (1, 1), (2, 0)]]
    sums = [sp.expand(sum(R[x] for x in l)) for l in lines]
    magic = all(sp.expand(s - sums[0]) == 0 for s in sums)
    m = sp.expand(R[(1, 1)])
    S = sp.expand(R[(0, 0)] - m)
    D = sp.expand(R[(0, 2)] - m)
    L = {c: sp.expand(m + c[0] * S + c[1] * D) for c in CELLS9}
    consistent = all(sp.expand(L[POS[x]] - R[x]) == 0 for x in R)
    squares = all(sp.expand(R[x]).is_polynomial(mu) for x in R)
    nonzero = all(L[c] != 0 for c in CELLS9)
    nonprop = all(sp.simplify(L[a] / L[b]).free_symbols for a in CELLS9 for b in CELLS9 if a != b)
    print("magic:", magic, " layout consistent:", consistent, " nine cells non-zero:", nonzero,
          " pairwise non-proportional:", nonprop)
    # homogenise to binary octics in (mu, nu)
    hom = [sp.Poly(sp.expand(nu**8 * f.subs(mu, mu / nu)), mu, nu) for f in (m, S, D)]
    coeffs = [[int(h.coeff_monomial(mu**k * nu**(8 - k))) for k in range(9)] for h in hom]
    return coeffs


# ------------------------------------------------------------- canonical form over F_p (independent)
def sym_matrices():
    mats = []
    for r in range(4):
        for f in range(2):
            def g(c, r=r, f=f):
                i, j = c
                for _ in range(r):
                    i, j = -j, i
                if f:
                    j = -j
                return (i, j)
            a, c_ = g((1, 0))
            b, e = g((0, 1))
            mats.append(((a, b), (c_, e), g))
    return mats


def canon(msd, p, A):
    n = len(msd[0]) - 1
    qr = {(x * x) % p for x in range(1, p)}
    nr = next(x for x in range(2, p) if x not in qr)
    stab = [M for M in sym_matrices() if sorted(M[2](c) for c in A) == sorted(A)]
    pgl = [(a, b, 0, 1) for a in range(1, p) for b in range(p)] + \
          [(a, b, 1, e) for a in range(p) for e in range(p) for b in range(p) if (a * e - b) % p]
    # precompute substitution columns: (a s + b t)^k (c s + e t)^(n-k)
    best = None
    for (a, b, c, e) in pgl:
        cols = []
        for k in range(n + 1):
            poly = [1]
            for (x, y) in [(a, b)] * k + [(c, e)] * (n - k):
                new = [0] * (len(poly) + 1)
                for i, co in enumerate(poly):
                    new[i + 1] = (new[i + 1] + x * co) % p
                    new[i] = (new[i] + y * co) % p
                poly = new
            cols.append(poly)
        t = [[sum(cols[k][i] * f[k] for k in range(n + 1)) % p for i in range(n + 1)] for f in msd]
        for (M1, M2, _) in stab:
            S2 = [(M1[0] * t[1][i] + M1[1] * t[2][i]) % p for i in range(n + 1)]
            D2 = [(M2[0] * t[1][i] + M2[1] * t[2][i]) % p for i in range(n + 1)]
            u = [t[0], S2, D2]
            flat = u[0] + u[1] + u[2]
            lead = next(x for x in flat if x)
            lam = pow(lead, -1, p) if lead in qr else nr * pow(lead, -1, p) % p
            u = tuple(tuple(x * lam % p for x in f) for f in u)
            if best is None or u < best:
                best = u
    return best


def nondegenerate(msd, p):
    n = len(msd[0]) - 1
    L = [[(msd[0][k] + i * msd[1][k] + j * msd[2][k]) % p for k in range(n + 1)] for (i, j) in CELLS9]
    if any(not any(x) for x in L):
        return False
    for a, b in itertools.combinations(range(9), 2):
        if all((L[a][k] * L[b][l] - L[a][l] * L[b][k]) % p == 0 for k in range(n + 1) for l in range(n + 1)):
            return False
    return True


def main():
    coeffs = exact_checks()
    runs = [json.loads(l) for l in open(sys.argv[1])] if len(sys.argv) > 1 else []
    for p in (5, 7, 11, 13):
        red = [[x % p for x in f] for f in coeffs]
        good = nondegenerate(red, p)
        line = "p=%d chart good: %s" % (p, good)
        if good:
            cf = canon(red, p, A6k)
            hits = [r for r in runs if r["name"] == "6k" and r["p"] == p and r["d"] == 4]
            if hits:
                found = any(tuple(tuple(c[k]) for k in ("m", "S", "D")) == cf for c in hits[0]["classes"])
                line += "; census classes of 6k at d=4: %d; Bremner's class among them: %s" % (len(hits[0]["classes"]), found)
        print(line)


if __name__ == "__main__":
    main()
