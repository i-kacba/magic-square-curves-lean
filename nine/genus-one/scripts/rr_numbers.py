"""Riemann-Roch and node bookkeeping for symmetric differentials on the nine-square surface.

Pure Python, exact integer / rational arithmetic, runs in a second:

    python3 rr_numbers.py            # prints the tables quoted in REPORT.md, sections 2 and 6

Notation: V in P^8 the nine-square surface (256 nodes), W its minimal resolution, E the sum
of the exceptional curves, h the hyperplane class (K = 3h, h^2 = 64), Z the smooth double
cover of V branched at the nodes.  All formulas are proved in REPORT.md, section 2.
"""
from fractions import Fraction as Fr
from itertools import combinations

# --- the arrangement -------------------------------------------------------
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def collinear(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) == (b[1] - a[1]) * (c[0] - a[0])


TRIPLES = [t for t in combinations(CELLS, 3) if collinear(*t)]
PAIRS_ON_TRIPLE = {frozenset(p) for t in TRIPLES for p in combinations(t, 2)}
DOUBLE = [p for p in combinations(CELLS, 2) if frozenset(p) not in PAIRS_ON_TRIPLE]
assert len(TRIPLES) == 8 and len(DOUBLE) == 12
assert not any(collinear(a, b, c) and collinear(a, b, d) for a, b, c, d in combinations(CELLS, 4))
per_line = {c: (sum(c in t for t in TRIPLES), sum(c in p for p in DOUBLE)) for c in CELLS}
assert sorted(per_line.values()) == [(2, 4)] * 4 + [(3, 2)] * 4 + [(4, 0)]

# Euler numbers: strata of the plane and fibre cardinalities of the (Z/2)^8-cover
e_open = 3 - (9 * 2 - (8 * 2 + 12 * 1))                    # complement of the nine lines
e_lines = sum(2 - (t + d) for (t, d) in per_line.values())  # lines minus special points
assert e_open == 13 and e_lines == -30 and e_open + e_lines + 20 == 3
e_V = 256 * e_open + 128 * e_lines + 64 * 12 + 32 * 8
NODES = 32 * 8
c2_W = e_V + NODES
K2 = 256 * Fr(9, 4)
chi_W = (K2 + c2_W) / 12
H2 = 64
assert (e_V, c2_W, K2, chi_W, NODES) == (512, 768, 576, 112, 256)
# the double cover Z of V branched at the nodes
K2_Z, c2_Z = 2 * K2, 2 * e_V - NODES
assert (K2_Z, c2_Z, (K2_Z + c2_Z) / 12) == (1152, 768, 160)
# orbifold Chern numbers of V: c2_orb = c2(W) - (3/2) * nodes
assert c2_W - Fr(3, 2) * NODES == Fr(c2_Z, 2) == 384


# --- Riemann-Roch ------------------------------------------------------------
def chi_sym(m, K2, c2, KL=0, L2=0):
    """chi(S^m Omega_X (x) L) on a smooth projective surface X."""
    base = Fr(m + 1, 12) * ((2 * m * m - 2 * m + 1) * K2 - (2 * m * m + 4 * m - 1) * c2)
    return base + Fr(m * (m + 1), 2) * KL + Fr(m + 1, 2) * (L2 - KL)


def chi_W_twist(m, n):
    """chi(W, S^m Omega_W(n h))."""
    return chi_sym(m, K2, c2_W, KL=3 * H2 * n, L2=H2 * n * n)


def cond(m, p):
    """Number of linear conditions at one node for 'pole of order <= p along the exceptional
    curve' (p = 0: regular; p < 0: zero of order -p) on a germ of an invariant symmetric
    m-differential on the smooth double cover of the node (REPORT.md, Lemma 2.3)."""
    tot = 0
    for d in range(m % 2, m - 2 * p, 2):
        k = (m - d) // 2 - p
        tot += (d + 1) * (m + 1) - max(0, d - k + 1) * max(0, m - k + 1)
    return tot


def mu_orb(m):
    """Orbifold Riemann-Roch correction of one node: chi(V, S^[m]) = chi(W, S^m) + 256*mu_orb."""
    return Fr((m + 1) * (2 * m * m + 4 * m - 1 + (-1) ** m), 8)


def chi_orb(m, n):
    """chi of the reflexive sheaf of symmetric m-differentials on V minus the nodes, twist n*h."""
    return chi_W_twist(m, n) + NODES * mu_orb(m)


def lower_bound(m, n, p):
    """Lower bound for h^0(W, S^m Omega_W(n h + p E)); valid when h^2 of the orbifold sheaf
    vanishes (m >= 4, n in {0,-1,-2,...}: REPORT.md 2.5)."""
    return chi_orb(m, n) - NODES * cond(m, p)


if __name__ == "__main__":
    # checks of the closed forms
    for m in range(0, 60):
        assert chi_W_twist(m, 0) == -16 * (m + 1) * (2 * m * m + 22 * m - 7)
        for n in range(-3, 4):
            assert chi_orb(m, -n) == (m + 1) * (32 * m * m - 224 * m + 80 + 32 * (-1) ** m
                                                - 96 * n * m + 32 * n * n + 96 * n)
        # the orbifold number is the invariant part of chi on Z (holomorphic Lefschetz, 256 fixed points)
        assert chi_orb(m, 0) == (chi_sym(m, K2_Z, c2_Z) + NODES * Fr((-1) ** m * (m + 1), 4)) / 2
    assert chi_W_twist(1, 0) == -544       # = -h^{1,1}(W): h^{1,1} = 544
    # Kummer check of mu_orb: 16 nodes, chi_orb = 2(-1)^m (m+1), chi(Km, S^m) = -2(m+1)(2m^2+4m-1)
    for m in range(0, 30):
        assert chi_sym(m, 0, 24) + 16 * mu_orb(m) == 2 * (-1) ** m * (m + 1)
    # leading coefficients: 11/108 per node (Bogomolov-De Oliveira), 1/4 orbifold
    big = 6000
    print("cond(m,0)/m^3 at m=%d: %.6f (11/108 = %.6f)" % (big, cond(big, 0) / big ** 3, 11 / 108))
    print("invariants: e(V)=%d c2(W)=%d K^2=%d chi(O_W)=%d; Z: K^2=%d c2=%d chi=%d"
          % (e_V, c2_W, K2, chi_W, K2_Z, c2_Z, (K2_Z + c2_Z) / 12))
    print("Bruin-Thomas-Varilly-Alvarado check: lower bound for h^0(S^47 Omega_W) =", lower_bound(47, 0, 0),
          "; at m=46:", lower_bound(46, 0, 0))
    assert lower_bound(47, 0, 0) == 8448

    def first(n, pfun, mmax=400):
        for m in range(4, mmax):
            if lower_bound(m, n, pfun(m)) > 0:
                return m, lower_bound(m, n, pfun(m))
        return None

    print("\nleast m >= 4 with positive lower bound for h^0(W, S^m Omega(-j h + p E)):")
    print("  regular (p = 0):        ", {j: first(-j, lambda m: 0) for j in (0, 1, 2, 3, 4)})
    print("  off the nodes (p = m//2):", {j: first(-j, lambda m: m // 2) for j in (0, 1, 2, 3, 4)})
    print("\n  j  p  least m  bound   (kills genus <= 1 curves with p*S1 < j*d)")
    for j in (1, 2, 3):
        for p in range(0, 9):
            r = first(-j, lambda m, p=p: min(p, m // 2))
            print("  %d  %d  %5d  %6d   ratio j/p = %s" % (j, p, r[0], r[1], "inf" if p == 0 else "%.3f" % (j / p)))
    print("\nsmall table of lower bounds LB(m, -j, p) (blank = not positive):")
    print("   m  orb j=0   orb j=1   orb j=2   | p=1,j=1  p=2,j=1  p=3,j=1  p=4,j=1")
    for m in range(4, 21):
        row = [lower_bound(m, 0, m // 2), lower_bound(m, -1, m // 2), lower_bound(m, -2, m // 2)]
        row += [lower_bound(m, -1, min(p, m // 2)) for p in (1, 2, 3, 4)]
        print("  %2d " % m + " ".join("%9s" % (int(v) if v > 0 else "") for v in row))
