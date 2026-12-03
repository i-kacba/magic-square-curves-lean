"""Local asymptotic invariants of cyclic quotient surface singularities (PART3.md section 1).

For y = C^2 / mu_r acting by (x, y) -> (zeta x, zeta^q y), with minimal resolution U~ -> U, Asega,
De Oliveira and Weiss define
    hbar0(y, m) = dim H^0(U~ - E, S^m Omega) / H^0(U~, S^m Omega),
    h1(y, m)    = h^0(U, R^1 sigma_* S^m Omega),
with hbar0 + h1 ~ (c2(y) - c1^2(y)) m^3 / 6.  The resolution is toric, so both sides
split by torus weight e in the invariant lattice M.  Writing a form as a monomial in x, y
times a binary form F(xi, eta) of degree m in xi = dlog x, eta = dlog y, the form is
holomorphic along the toric divisor of a ray v in N exactly when
    (v2 xi - v1 eta)^(m - <e, v>)  divides  F.
So in weight e the quotient has dimension
    dim V_e - dim W_e,   dim V_e = max(0, m + 1 - sum_{axes} max(0, m - <e, v>)),
                         dim W_e = max(0, m + 1 - sum_{all rays} max(0, m - <e, v>)),
the rays of the two axes being (1,0), (0,1) and the exceptional rays those of the
Hirzebruch-Jung resolution.  Exact rational arithmetic; the cubic coefficient is the exact
integral of the piecewise-linear limit (cubic_coefficient), cross-checked against the lattice
sum hbar0(r, q, m) at m = 6r for r <= 6.

  python surfaces/invariants/local_invariants.py
"""
import json
import os
from fractions import Fraction as Fr
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))


def hj_rays(r, q):
    """Exceptional rays of the minimal resolution of 1/r(1,q), as vectors in N = Z^2 + Z(1,q)/r,
    and the Hirzebruch-Jung self-intersections.  v_0 = (0,1), v_1 = (1,q)/r, v_{i+1} = b_i v_i - v_{i-1}."""
    assert gcd(r, q) == 1 and 0 < q < r
    # continued fraction r/q = b1 - 1/(b2 - ...)
    bs = []
    a, b = r, q
    while b:
        c = -(-a // b)
        bs.append(c)
        a, b = b, c * b - a
    vs = [(Fr(0), Fr(1)), (Fr(1, r), Fr(q, r))]
    for bi in bs:
        nxt = (bi * vs[-1][0] - vs[-2][0], bi * vs[-1][1] - vs[-2][1])
        vs.append(nxt)
    assert vs[-1] == (Fr(1), Fr(0)), vs
    return vs[1:-1], bs


def lattice_points(r, q, bound):
    """Invariant weights e = (e1, e2) >= 0 with e1 + q e2 = 0 mod r, e1, e2 <= bound."""
    for e2 in range(bound + 1):
        for e1 in range(bound + 1):
            if (e1 + q * e2) % r == 0:
                yield e1, e2


def hbar0(r, q, m):
    rays, _ = hj_rays(r, q)
    total = 0
    # beyond <e, v> >= m for every ray nothing changes; e1, e2 <= m * r is a safe bound
    bound = m * r
    for e1, e2 in lattice_points(r, q, bound):
        ax = max(0, m - e1) + max(0, m - e2)
        V = max(0, m + 1 - ax)
        if V == 0:
            continue
        ex = 0
        for v in rays:
            pair = e1 * v[0] + e2 * v[1]
            assert pair.denominator == 1
            ex += max(0, m - int(pair))
        W = max(0, m + 1 - ax - ex)
        total += V - W
    return total


def local_chern(r, q):
    """(c2(y) - c1^2(y), 3 c2(y) - c1^2(y)) in Blache's normalisation:
    c2(y) = e(E) - 1/r, c1^2(y) = K_{U~}^2 - K_U^2 (local) = (sum a_i E_i)^2 with K_{U~} = sigma^*K_U + sum a_i E_i."""
    _, bs = hj_rays(r, q)
    n = len(bs)
    # discrepancies a_i: (K + sum a E).E_j = 0 adjunction: K.E_j = b_j - 2, so sum_i a_i E_i.E_j = -(b_j - 2)
    import sympy
    M = sympy.zeros(n, n)
    for i in range(n):
        M[i, i] = -bs[i]
        if i + 1 < n:
            M[i, i + 1] = M[i + 1, i] = 1
    # K_{U~} = sigma^* K_U + sum a_i E_i; K_{U~}.E_j = b_j - 2 and (sigma^*K_U).E_j = 0,
    # so (sum a_i E_i).E_j = b_j - 2
    a = M.solve(sympy.Matrix([b - 2 for b in bs]))
    c1sq = sum(a[i] * a[j] * M[i, j] for i in range(n) for j in range(n))
    c2 = (n + 1) - Fr(1, r)
    c1sq = Fr(int(sympy.fraction(c1sq)[0]), int(sympy.fraction(c1sq)[1]))
    return c2 - c1sq, 3 * c2 - c1sq, [str(x) for x in a]


def clip(poly, c0, c1, c2):
    """Clip a convex polygon (list of Fraction pairs) to the half-plane c0 + c1 t1 + c2 t2 >= 0."""
    out = []
    n = len(poly)
    for i in range(n):
        P, Q = poly[i], poly[(i + 1) % n]
        fp = c0 + c1 * P[0] + c2 * P[1]
        fq = c0 + c1 * Q[0] + c2 * Q[1]
        if fp >= 0:
            out.append(P)
        if (fp > 0 and fq < 0) or (fp < 0 and fq > 0):
            lam = fp / (fp - fq)
            out.append((P[0] + lam * (Q[0] - P[0]), P[1] + lam * (Q[1] - P[1])))
    return out


def area_centroid(poly):
    A = Fr(0)
    cx = cy = Fr(0)
    n = len(poly)
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % n]
        cr = x0 * y1 - x1 * y0
        A += cr
        cx += (x0 + x1) * cr
        cy += (y0 + y1) * cr
    A /= 2
    if A == 0:
        return Fr(0), (Fr(0), Fr(0))
    return A, (cx / (6 * A), cy / (6 * A))


def cubic_coefficient(r, q):
    """Exact leading coefficient of hbar0(y, m): (1/r) * integral over t >= 0 of
    min(max(0, 1 - a(t)), b(t)),  a = max(0,1-t1) + max(0,1-t2),  b = sum_exc max(0, 1 - <t,v>).
    The plane is cut along t1 = 1, t2 = 1, <t,v> = 1; on each cell 1 - a and b are affine, and the
    cell is cut again along 1 - a = 0 and 1 - a = b, so the integrand is affine on every piece."""
    rays, _ = hj_rays(r, q)
    box = [(Fr(0), Fr(0)), (Fr(r), Fr(0)), (Fr(r), Fr(r)), (Fr(0), Fr(r))]
    cells = [box]
    cuts = [(Fr(-1), Fr(1), Fr(0)), (Fr(-1), Fr(0), Fr(1))] + [(Fr(-1), v[0], v[1]) for v in rays]
    for c in cuts:
        new_cells = []
        for P in cells:
            for sgn in (1, -1):
                Q = clip(P, sgn * c[0], sgn * c[1], sgn * c[2])
                if len(Q) >= 3 and area_centroid(Q)[0] != 0:
                    new_cells.append(Q)
        cells = new_cells
    total = Fr(0)
    for P in cells:
        A, (x, y) = area_centroid(P)
        # affine forms valid on the cell (decided at its centroid)
        al = [Fr(1), Fr(0), Fr(0)]           # 1 - a(t) = al0 + al1 t1 + al2 t2
        if x < 1:
            al = [al[0] - 1, al[1] + 1, al[2]]
        if y < 1:
            al = [al[0] - 1, al[1], al[2] + 1]
        be = [Fr(0), Fr(0), Fr(0)]           # b(t)
        for v in rays:
            if v[0] * x + v[1] * y < 1:
                be = [be[0] + 1, be[1] - v[0], be[2] - v[1]]
        # integrand min(max(0, al), be) with be >= 0 on the cell: cut along al = 0 and al = be
        for Q1 in (clip(P, *al),):
            if len(Q1) < 3:
                continue
            for part, form in ((clip(Q1, be[0] - al[0], be[1] - al[1], be[2] - al[2]), al),
                               (clip(Q1, al[0] - be[0], al[1] - be[1], al[2] - be[2]), be)):
                if len(part) < 3:
                    continue
                Ap, (xp, yp) = area_centroid(part)
                total += Ap * (form[0] + form[1] * xp + form[2] * yp)
    return total / r


def main():
    out = {}
    cases = [(2, 1, "A1"), (3, 2, "A2"), (4, 3, "A3"), (6, 5, "A5"), (3, 1, "1/3(1,1)"), (4, 1, "1/4(1,1)"),
             (5, 1, "1/5(1,1)"), (6, 1, "1/6(1,1)"), (7, 2, "[4,2] = 1/7(1,2)"),
             (15, 4, "[4,4] = 1/15(1,4)"), (12, 7, "[2,4,2] = 1/12(1,7)"), (5, 2, "[3,2] = 1/5(1,2)")]
    for r, q, name in cases:
        A = cubic_coefficient(r, q)
        # cross-check: the exact lattice sum at m = 6 r divided by m^3 approaches A from above
        mm = 6 * r if r <= 6 else 0
        approx = Fr(hbar0(r, q, mm), mm ** 3) if mm else Fr(0)
        w, bmy, disc = local_chern(r, q)
        h1 = w / 6 - A
        out[name] = {"r": r, "q": q, "hbar0_cubic": str(A), "c2_minus_c1sq": str(w), "3c2_minus_c1sq": str(bmy),
                     "h1_cubic": str(h1), "h1_over_bmy": float(h1 / bmy), "discrepancies": disc,
                     "lattice_check_m": mm, "lattice_check_value": float(approx)}
        print("%-22s hbar0 = %-10s (%.4f; lattice sum at m=%d: %.4f)  (c2-c1^2)/6 = %-8s h1 = %-10s (%.4f)  h1/(3c2-c1^2) = %.4f" % (
            name, A, float(A), mm, float(approx), w / 6, h1, float(h1), float(h1 / bmy)), flush=True)
    json.dump(out, open(os.path.join(HERE, "local_invariants.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
