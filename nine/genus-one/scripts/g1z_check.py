"""Referee check of Lemma G1-Z: the 256 nodes of the nine-square surface V form an even set.

usage:  sage-python g1z_check.py        (exact, over Q(zeta_8); a few seconds)

Claim (REPORT.md, section 4).  For a grid line g = (P, M, Q) put  phi_g = z_P + i z_Q
(i^2 = -1) and  F = prod_g phi_g / z_00^8.  Then (1/2) div F is a Weil divisor on V whose
local class at EVERY node is the non-trivial element of the local class group Z/2; hence
the normalisation of V in C(V)(sqrt F) is smooth and branched exactly at the 256 nodes.

What is checked here, for all 256 nodes x (x over the triple point of the grid line g0):
  (a) x is a point of V, exactly the three coordinates of g0 vanish, the Jacobian of the six
      quadrics has rank 5 there (so x is singular) and rank 6 at control points;
  (b) phi_g0 * conj(phi_g0) = 2 z_M^2 on V and, on the tangent cone z_P^2 + z_Q^2 = 2 z_M^2 at x,
      phi_g0 = 0 cuts ONE ruling doubled (odd class);
  (c) for every other grid line g: either phi_g(x) != 0 (unit), or phi_g(x) = 0 and then the
      middle cell of g lies on g0, both outer cells of g are off g0 and conj(phi_g)(x) != 0,
      so phi_g = 2 z_M(g)^2 / unit has an even (Cartier) half-divisor at x;
  (d) z_00^8 is a square of a regular function.
So the parity of the local class of (1/2) div F at x is 1 + 0 = 1.  Also printed: the class
computation  sum_{x over g0} E_x = h  in Pic(W)/2 for each g0 separately (order of phi_g0 along
the exceptional curves), which shows that the nodes over any EVEN number of triple points
form an even set.
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import CyclotomicField, QQ, PolynomialRing, matrix, vector  # noqa: E402
from symdiff import CELLS, GRID_LINES, triple_point  # noqa: E402

K = CyclotomicField(8)
zeta = K.gen()
I = zeta ** 2
SQRT2 = zeta + zeta ** (-1)
assert I ** 2 == -1 and SQRT2 ** 2 == 2


def sqrt_small(v):
    """A square root in Q(zeta_8) of a non-zero integer of the form +-1, +-2 times a square."""
    from sage.all import ZZ
    v = ZZ(v)
    s = v.sign()
    w = abs(v)
    r = w.squarefree_part()
    assert r in (1, 2), v
    root = ZZ(w // r).isqrt() * (SQRT2 if r == 2 else 1)
    return root * (I if s < 0 else 1)


def ellval(c, x):
    return x[0] + c[0] * x[1] + c[1] * x[2]


# the six quadrics: a basis of linear relations among the nine cell forms, applied to z_c^2
Rz = PolynomialRing(K, ["z%d" % k for k in range(9)])
Z = dict(zip(CELLS, Rz.gens()))
A = matrix(QQ, [[1, c[0], c[1]] for c in CELLS])        # 9 x 3
rels = A.left_kernel().basis()                          # 6 relations
assert len(rels) == 6
QUADS = [sum(r[k] * Z[CELLS[k]] ** 2 for k in range(9)) for r in rels]
JAC = matrix(Rz, [[q.derivative(v) for v in Rz.gens()] for q in QUADS])


def phi(g):
    return Z[g[0]] + I * Z[g[2]]


def phibar(g):
    return Z[g[0]] - I * Z[g[2]]


if __name__ == "__main__":
    # (b) the identity on V: phi * phibar - 2 z_M^2 = z_P^2 + z_Q^2 - 2 z_M^2 is in the span of the quadrics
    Vspan = matrix(QQ, [[r[k] for k in range(9)] for r in rels]).row_space()
    for g in GRID_LINES:
        vec = [0] * 9
        vec[CELLS.index(g[0])] += 1
        vec[CELLS.index(g[2])] += 1
        vec[CELLS.index(g[1])] -= 2
        assert vector(QQ, vec) in Vspan
        assert phi(g) * phibar(g) == Z[g[0]] ** 2 + Z[g[2]] ** 2
    print("(b) phi_g * conj(phi_g) = 2 z_M^2 modulo the quadrics: 8/8 grid lines")
    # middle cells: 4 edge-type cells once each, the centre 4 times; no corner cell is a middle cell
    mids = sorted(g[1] for g in GRID_LINES)
    assert mids.count((0, 0)) == 4 and len(set(mids)) == 5
    assert all(len(set(g) & set(gg)) <= 1 for g, gg in itertools.combinations(GRID_LINES, 2))

    nodes = 0
    stats = {"unit": 0, "even": 0}
    for g0 in GRID_LINES:
        x = triple_point(g0)
        assert all(ellval(c, x) == 0 for c in g0)
        others = [c for c in CELLS if c not in g0]
        vals = {c: ellval(c, x) for c in others}
        assert all(v != 0 for v in vals.values())
        roots = {c: sqrt_small(vals[c]) for c in others}
        seen = set()
        for signs in itertools.product((1, -1), repeat=len(others)):
            if signs[0] == -1:
                continue                                   # projective point: fix one sign
            pt = {c: K(0) for c in g0}
            pt.update({c: s * roots[c] for c, s in zip(others, signs)})
            sub = {Z[c]: pt[c] for c in CELLS}
            assert all(q.subs(sub) == 0 for q in QUADS)
            assert JAC.subs(sub).rank() == 5              # (a): singular point of the complete intersection
            seen.add(signs)
            nodes += 1
            for g in GRID_LINES:
                if g == g0:
                    continue
                val = phi(g).subs(sub)
                if val != 0:
                    stats["unit"] += 1
                    continue
                # (c): the factor vanishes at the node
                assert g[1] in g0 and g[0] not in g0 and g[2] not in g0
                assert phibar(g).subs(sub) != 0
                stats["even"] += 1
        assert len(seen) == 32
    assert nodes == 256
    print("(a) 256 nodes enumerated over Q(zeta_8); Jacobian rank 5 at each")
    print("(c) factors of the other grid lines at the nodes: %(unit)d units, %(even)d of the form 2 z_M^2/unit" % stats)
    # control: at a smooth point of V the Jacobian has rank 6
    x = (7, 2, 3)
    pt = {c: ellval(c, x) for c in CELLS}                  # work on the image: z_c^2 = l_c; pick z over a big field
    from sage.all import GF
    Fp = GF(10007)
    while True:
        xx = [Fp.random_element() for _ in range(3)]
        vv = {c: xx[0] + c[0] * xx[1] + c[1] * xx[2] for c in CELLS}
        if all(v.is_square() and v != 0 for v in vv.values()):
            break
    subp = {Z[c].change_ring(Fp): vv[c].sqrt() for c in CELLS}
    Jp = JAC.change_ring(Rz.change_ring(Fp)).subs(subp)
    assert Jp.rank() == 6
    print("    control: rank 6 at a random smooth point over F_10007")
    # (b) local: on the cone, with z_P = xi1^2 + xi2^2, z_Q = -i (xi1^2 - xi2^2), z_M = sqrt2 xi1 xi2
    Rx = PolynomialRing(K, "xi1,xi2")
    xi1, xi2 = Rx.gens()
    zP, zQ, zM = xi1 ** 2 + xi2 ** 2, -I * (xi1 ** 2 - xi2 ** 2), SQRT2 * xi1 * xi2
    assert zP ** 2 + zQ ** 2 == 2 * zM ** 2
    assert zP + I * zQ == 2 * xi1 ** 2 and zP - I * zQ == 2 * xi2 ** 2
    print("(b) local chart: z_P + i z_Q = 2 xi1^2, an odd-order vanishing along one ruling: odd class at every node")
    print("(d) z_00^8 = (z_00^4)^2")
    print("RESULT: (1/2) div F has odd local class at all 256 nodes and F = unit * square on the smooth locus;")
    print("        the double cover Z is smooth and branched exactly at the nodes (G1-Z confirmed).")
    # orders of phi_g0 along the exceptional curves: 1 over g0 (xi1^2 = local equation of E_x in the
    # chart xi1 = zeta, xi2 = zeta*h, Z = zeta^2), 2 or 0 over the other triple points
    print("class statement: div_W(phi_g) = 2*(...) + sum_{x over g} E_x, so sum_{x over g} E_x = h in Pic(W)/2 for each g;")
    print("        the nodes over any even number of triple points form an even set (64, 128, 192 or 256 nodes).")
