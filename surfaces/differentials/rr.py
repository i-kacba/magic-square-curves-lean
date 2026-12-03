"""Riemann-Roch numbers for symmetric differentials on the seven- and eight-square surfaces and on the node-branched
double cover Z of 8a.

  chi(X~, S^m Omega)  = (m+1)/12 [ (2m^2 - 2m + 1) K^2 - (2m^2 + 4m - 1) c2 ]            (smooth surface)
  chi(X, S^[m])       = chi(X~, S^m Omega) + n (m+1)(2m^2 + 4m - 1 + (-1)^m)/8           (n nodes; sections over X minus
                                                                                         the nodes; local node term as in
                                                                                         nine/genus-one/REPORT.md 2.4)
Invariants (surfaces/invariants/REPORT.md): k = 7: K^2 = 16, c2 = 80; k = 8: K^2 = 128, c2 = 256; nodes per
configuration from NAMES.md.  Z (8a, branched exactly at the 96 nodes): K_Z^2 = 256, c2(Z) = 224 (literature/MIYAOKA.md
section 4); its involution has 96 fixed points, so chi(Z)^+ = chi(X_8a, S^[m]) and chi(Z)^- = chi(Z) - chi(Z)^+.
Exact (fractions).  Run: python3 -B rr.py
"""
from fractions import Fraction as Fr


def chi_smooth(m, K2, c2):
    return Fr(m + 1, 12) * ((2 * m * m - 2 * m + 1) * K2 - (2 * m * m + 4 * m - 1) * c2)


def chi_orb(m, K2, c2, n):
    return chi_smooth(m, K2, c2) + Fr(n * (m + 1) * (2 * m * m + 4 * m - 1 + (-1) ** m), 8)


NODES = {"7a": 40, "7b": 32, "7c": 32, "7d": 24, "7e": 24, "7f": 24, "7g": 24, "7h": 16, "8a": 96, "8b": 80, "8c": 64}
INV = {7: (16, 80), 8: (128, 256)}

print("chi(X, S^[m]) (sections over X minus the nodes), m = 1..30: first m with chi > 0")
for name, n in NODES.items():
    K2, c2 = INV[int(name[0])]
    vals = [chi_orb(m, K2, c2, n) for m in range(1, 200)]
    first = next((m for m, v in zip(range(1, 200), vals) if v > 0), None)
    print(f"  {name} ({n} nodes): chi at m = 4, 6, 10: {vals[3]}, {vals[5]}, {vals[9]}; first positive m < 200: {first}")

print("\nZ = node-branched double cover of 8a: K^2 = 256, c2 = 224")
for m in (3, 4, 20, 21, 22, 23, 30):
    cz = chi_smooth(m, 256, 224)
    cp = chi_orb(m, 128, 256, 96)
    print(f"  m = {m}: chi(Z, S^m Omega) = {cz}, invariant part {cp}, anti-invariant part {cz - cp}")
first = next(m for m in range(1, 100) if chi_smooth(m, 256, 224) > 0 and chi_orb(m, 128, 256, 96) > 0
             and chi_smooth(m, 256, 224) - chi_orb(m, 128, 256, 96) > 0)
print(f"  least m with all three positive: {first}")
assert first == 22
