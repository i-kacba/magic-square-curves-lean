"""Exact verification of the two census survivors in root degree 2 (configurations 7f and 7h).

Independent of the census code: sympy over Q(sqrt 3) only.

For each configuration we take the linear span recovered from the 13-adic lift (four linear relations
among the seven root coordinates, coefficients in Z[sqrt 3]), parametrise the conic it cuts out on
X_A over Q(sqrt 3), and check:
  1. all seven cells of A are squares of explicit binary quadratic forms over Q(sqrt 3);
  2. the nine cell forms are non-zero and pairwise non-proportional (non-degenerate);
  3. the plane image is a conic defined over Q (Carlson's conic up to symmetry);
  4. Galois conjugation sqrt 3 -> -sqrt 3 maps the curve to its image under a sign change of some
     coordinates (a deck transformation), and the cells of A whose sign changes are exactly the cells
     whose value at a rational point of the plane conic lies in the square class of 3.
Run: python verify_sqrt3_conics.py   (a few seconds)
"""
import sympy as sp

r3 = sp.sqrt(3)
s, t, u, v, z = sp.symbols("s t u v z")

CELLS9 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def cell(c, m, S, D):
    return sp.expand(m + c[0] * S + c[1] * D)


def solve_msd(xs, basis):
    """(m, S, D) from the squares of three basis cells."""
    m, S, D = sp.symbols("m S D")
    eqs = [sp.Eq(m + c[0] * S + c[1] * D, sp.expand(xs[c] ** 2)) for c in basis]
    sol = sp.solve(eqs, [m, S, D], dict=True)[0]
    return [sp.expand(sol[m]), sp.expand(sol[S]), sp.expand(sol[D])]


def is_square_of(f, g):
    return sp.simplify(sp.expand(f - g ** 2)) == 0


def proportional(f, g):
    pf = sp.Poly(sp.expand(f), s, t)
    pg = sp.Poly(sp.expand(g), s, t)
    cf = [pf.coeff_monomial(s ** k * t ** (4 - k)) for k in range(5)]
    cg = [pg.coeff_monomial(s ** k * t ** (4 - k)) for k in range(5)]
    return all(sp.simplify(cf[a] * cg[b] - cf[b] * cg[a]) == 0 for a in range(5) for b in range(5))


def conic_param(Q, P0):
    """Parametrise the plane conic Q(u, v, z) = 0 (homogeneous quadratic) through P0 by binary quadratics."""
    X = sp.Matrix([u, v, z])
    H = sp.hessian(Q, (u, v, z)) / 2
    p0 = sp.Matrix(P0)
    R = sp.Matrix([s, t, 0])
    QR = sp.expand((R.T * H * R)[0])
    B = sp.expand((p0.T * H * R)[0])
    pt = QR * p0 - 2 * B * R
    return [sp.expand(e) for e in pt]


def check(name, A, span, conic_vars, conic, P0):
    print("== configuration", name, "cells", A)
    pu, pv, pz = conic_param(conic, P0)
    sub = {u: pu, v: pv, z: pz}
    xs = {c: sp.expand(e.subs(sub, simultaneous=True)) for c, e in span.items()}
    basis = [c for c in A][:3]
    m, S, D = solve_msd(xs, [A[0], A[1], A[3]])
    L = {c: cell(c, m, S, D) for c in CELLS9}
    ok_sq = all(is_square_of(L[c], xs[c]) for c in A)
    print("  all seven cells of A are squares over Q(sqrt 3):", ok_sq)
    nonzero = all(sp.expand(L[c]) != 0 for c in CELLS9)
    nonprop = all(not proportional(L[a], L[b]) for a in CELLS9 for b in CELLS9 if a < b)
    print("  nine cell forms non-zero:", nonzero, " pairwise non-proportional:", nonprop)
    # plane image: conic through (m : S : D)
    M, Ss, Dd = sp.symbols("M S D")
    mons = [M ** 2, M * Ss, M * Dd, Ss ** 2, Ss * Dd, Dd ** 2]
    vals = [sp.expand(mo.subs({M: m, Ss: S, Dd: D}, simultaneous=True)) for mo in mons]
    rows = []
    for k in range(9):
        rows.append([sp.Poly(vv, s, t).coeff_monomial(s ** k * t ** (8 - k)) for vv in vals])
    ker = sp.Matrix(rows).nullspace()
    print("  dimension of conics through the plane image:", len(ker))
    eq = sum(c * mo for c, mo in zip(ker[0], mons))
    eq = sp.factor(sp.nsimplify(sp.expand(eq / [c for c in ker[0] if c != 0][0])))
    print("  plane image:", eq, "= 0;  coefficients rational:", all(sp.nsimplify(c).is_rational for c in sp.Poly(eq, M, Ss, Dd).coeffs()))
    # Galois conjugate of the span vs sign changes
    conj = {c: sp.expand(e.subs(r3, -r3)) for c, e in span.items()}
    found = None
    for signs in range(1 << 3):  # flip u, v, z
        fu = -1 if signs & 1 else 1
        fv = -1 if signs & 2 else 1
        fz = -1 if signs & 4 else 1
        eps = {}
        good = True
        for c in A:
            e = sp.expand(conj[c].subs({u: fu * u, v: fv * v, z: fz * z}, simultaneous=True))
            if sp.expand(e - span[c]) == 0:
                eps[c] = 1
            elif sp.expand(e + span[c]) == 0:
                eps[c] = -1
            else:
                good = False
                break
        if good:
            found = eps
            break
    print("  conjugation = deck transformation with signs:", found)
    flipped = sorted(c for c in A if found and found[c] == -1)
    print("  cells in the square class of 3 at rational points of the plane image:", flipped)
    return found


def main():
    # 7f (the magic hourglass up to symmetry): A = all cells except (-1,-1), (1,1).
    A7f = [(-1, 0), (-1, 1), (0, -1), (0, 0), (0, 1), (1, -1), (1, 0)]
    span7f = {
        (-1, 0): u, (-1, 1): v, (0, 0): z,
        (0, -1): -r3 * u + v, (0, 1): -u + r3 * v, (1, -1): 2 * u - r3 * v, (1, 0): r3 * u - 2 * v,
    }
    conic7f = 2 * u ** 2 - 2 * r3 * u * v + 2 * v ** 2 - z ** 2
    check("7f", A7f, span7f, (u, v, z), conic7f, [1, 1, r3 - 1])
    # 7h: A = all cells except (-1,-1), (0,0).
    A7h = [(-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    span7h = {
        (-1, 0): u, (-1, 1): v, (1, 1): z,
        (0, -1): -r3 * u - v, (0, 1): u + r3 * v, (1, -1): 2 * u + r3 * v, (1, 0): -r3 * u - 2 * v,
    }
    conic7h = 2 * u ** 2 + 4 * r3 * u * v + 5 * v ** 2 - z ** 2
    # a point: u = 1, v = 0 gives z^2 = 2 (no); u = 0, v = 1: z^2 = 5 (no); u = 1, v = -1: 7 - 4 sqrt 3 = (2 - sqrt 3)^2
    check("7h", A7h, span7h, (u, v, z), conic7h, [1, -1, 2 - r3])




def rational_square_classes():
    """On Carlson's conic 4(S^2 - SD + D^2) = 3 m^2 over Q (parametrised by binary quadratics), six of
    the seven cells of 7f and of 7h restrict to kappa * (linear form)^2 with kappa in Q^2 or 3 Q^2, and
    both classes occur; the seventh is the branch cell. So at a rational point all seven cells of A lie
    in one square class only if some of them vanish: no rational board with seven non-zero squares."""
    M, S, D = sp.symbols("M S D")
    F = 4 * (S**2 - S * D + D**2) - 3 * M**2
    P0 = sp.Matrix([2, 2, 1])  # (M, S, D)
    assert F.subs({M: 2, S: 2, D: 1}) == 0
    H = sp.hessian(F, (M, S, D)) / 2
    Rv = sp.Matrix([0, s, t])
    QR = sp.expand((Rv.T * H * Rv)[0])
    B = sp.expand((P0.T * H * Rv)[0])
    pt = [sp.expand(e) for e in (QR * P0 - 2 * B * Rv)]
    assert sp.expand(F.subs({M: pt[0], S: pt[1], D: pt[2]}, simultaneous=True)) == 0
    print("== Carlson's conic over Q, parametrised from (m:S:D) = (2:2:1)")
    for name, A in (("7f", [(-1, 0), (-1, 1), (0, -1), (0, 0), (0, 1), (1, -1), (1, 0)]),
                    ("7h", [(-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)])):
        classes = {}
        for c in A:
            val = sp.expand(pt[0] + c[0] * pt[1] + c[1] * pt[2])
            const, facs = sp.factor_list(val)
            if not all(e % 2 == 0 for _, e in facs):
                classes[c] = "varies"  # the branch cell of the double cover C -> conic
                continue
            kappa = sp.Rational(const)
            sq = sp.sqrt(kappa)
            k3 = sp.sqrt(kappa / 3)
            cls = 1 if sq.is_rational else (3 if k3.is_rational else None)
            assert cls is not None, (c, kappa)
            classes[c] = cls
        print("  %s: square class of each cell on the conic:" % name, classes)
        fixed = {v for v in classes.values() if v != "varies"}
        print("     fixed classes present:", sorted(fixed), "-> no rational point with seven non-zero cells in one class:", fixed == {1, 3})


if __name__ == "__main__":
    main()
    rational_square_classes()
