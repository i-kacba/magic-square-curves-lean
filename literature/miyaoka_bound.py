# Independent recomputation of the "G1-B" degree bound for curves of geometric genus 1 on the
# k-square surfaces X_k, from Miyaoka, Publ. RIMS 44 (2008), Theorem 1.3 (i) extended to reduced
# reducible curves by his Remark G (p. 408):
#   M(alpha) = alpha^2/2 (C^2 + 3CK - 6(g-1)) - 2 alpha (CK - 3(g-1)) + 3 c2 - K^2 >= 0,  0 <= alpha <= 1,
# applied on three surfaces: the resolution Y of X_k, the double cover Z of X_k branched exactly
# at the nodes (assumed to exist), and its blow-up Z' at the points over the nodes.
# The curve is D = the full orbit of C under the covering group (all components of genus 1) over a
# plane curve Gamma of degree d with multiplicities m_P at the kept triple points;
# S1 = sum m_P, S2 = sum m_P^2 >= S1^2 / T.  Exact rational arithmetic throughout.
#
# Usage: python3 -I miyaoka_bound.py
from fractions import Fraction as Fr

def qmin01(A, B, C):
    """Exact minimum of A a^2 + B a + C over a in [0, 1]."""
    vals = [C, A + B + C]
    if A > 0:
        v = Fr(-B) / (2 * Fr(A))
        if 0 <= v <= 1:
            vals.append(Fr(C) - Fr(B) * B / (4 * Fr(A)))
    return min(vals)

def survives(k, nodes, T, K2, c2Y, d, S1):
    N = 2 ** (k - 1)              # degree of X_k -> P^2
    kappa = Fr(k - 6, 2)          # K_X = pi^* O(kappa)
    nu = 2 ** (k - 4)             # nodes over each kept triple point
    S2 = Fr(S1 * S1, T)           # worst case (the forms decrease in S2)
    N1 = 4 * nu * S1              # sum over nodes of D.E_x  (D.E_x = 4 m_P)
    N2 = 16 * nu * S2             # sum of squares
    eV = c2Y - nodes              # Euler number of the nodal surface
    forms = []
    # Y (resolution): C^2 = N d^2 - N2/2, CK = N kappa d, g - 1 = 0
    C2, CK, g1, K2s, c2s = N * d * d - N2 / 2, N * kappa * d, 0, K2, c2Y
    forms.append((Fr(C2 + 3 * CK - 6 * g1, 2), -2 * (CK - 3 * g1), Fr(3 * c2s - K2s)))
    # Z (double cover branched exactly at the nodes): C^2 = 2N d^2, CK = 2N kappa d, g-1 = r/2 <= N1/2
    C2, CK, g1 = 2 * N * d * d, 2 * N * kappa * d, Fr(N1, 2)
    K2s, c2s = 2 * K2, 2 * eV - nodes
    forms.append((Fr(C2 + 3 * CK - 6 * g1, 2), -2 * (CK - 3 * g1), Fr(3 * c2s - K2s)))
    # Z' (blow-up of Z at the points over the nodes): C^2 = 2N d^2 - N2, CK = 2N kappa d + N1
    C2, CK = 2 * N * d * d - N2, 2 * N * kappa * d + N1
    K2s, c2s = 2 * K2 - nodes, 2 * eV - nodes + nodes
    forms.append((Fr(C2 + 3 * CK - 6 * g1, 2), -2 * (CK - 3 * g1), Fr(3 * c2s - K2s)))
    return all(qmin01(*f) >= 0 for f in forms), forms

def scan(name, k, nodes, T, lines_through_T, K2, c2Y, dmax):
    best = {}
    last = 0
    for d in range(1, dmax + 1):
        s1max = (lines_through_T * d) // 3   # Bezout: 3 S1 <= sum over lines of mult <= (#lines) d
        for S1 in range(0, s1max + 1):
            ok, _ = survives(k, nodes, T, K2, c2Y, d, S1)
            if ok:
                last = d
                best[S1] = d
    print(f"{name}: K^2={K2}, c2={c2Y}, nodes={nodes}; cover Z: K^2={2*K2}, c2={2*(c2Y-nodes)-nodes}")
    print(f"  largest surviving d up to {dmax}: {last}")
    print("  D(S1) for S1=0..12:", [best.get(s) for s in range(13)])

if __name__ == "__main__":
    # nine-square surface: 8 triple points, all 9 lines pass through triple points
    scan("X_9", 9, 256, 8, 9, 576, 768, 400)
    # eight-square surface with 96 nodes (released cell on two grid lines): 6 kept triple points,
    # 8 lines; the cover Z would have K^2 = 256 > c2 = 224
    scan("X_8 (96 nodes)", 8, 96, 6, 8, 128, 256, 400)
    # seven-square surface with 40 nodes: 5 kept triple points, 7 lines; Z would have K^2 = 32 < c2 = 40
    scan("X_7 (40 nodes)", 7, 40, 5, 7, 16, 80, 400)
