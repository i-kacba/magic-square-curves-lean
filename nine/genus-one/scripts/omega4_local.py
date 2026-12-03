"""Local form of Carlson's omega_4 on the resolved surface (REPORT.md, section 8).

usage:  sage-python omega4_local.py        (exact, a few seconds)

Prints, for omega_4 = N4(x; x cross dx) / (x0^2 prod_{c != centre} l_c):

 (i)   along each cell line, in coordinates (w, s) upstairs with w^2 = f: the orders in w of the
       coefficients of dw^k ds^(4-k), and the restriction of omega_4 to w = 0;
 (ii)  at the points over the 12 double points (w1^2 = f1, w2^2 = f2): omega_4 = c dw1^2 dw2^2,
       with the constant c (checked to be non-zero);
 (iii) along the exceptional curves, in the chart l_P = t^2, l_Q = t^2 s^2 of one node over each
       triple point: omega_4 restricted to t = 0 is c0(s) dt^4; prints c0 and its zeros.
"""
import itertools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, PolynomialRing, factor, matrix, vector  # noqa: E402
from symdiff import CELLS, GRID_LINES, cross, triple_point  # noqa: E402

R = PolynomialRing(QQ, "x0,x1,x2,w0,w1,w2")
x0, x1, x2, w0, w1, w2 = R.gens()
N4 = (x0 ** 2 * w0 ** 4 - x1 ** 2 * w1 ** 4 - x2 ** 2 * w2 ** 4 - 3 * (x1 ** 2 + x2 ** 2) * w1 ** 2 * w2 ** 2
      - 4 * x1 * x2 * w1 * w2 * (w1 ** 2 + w2 ** 2) + 3 * x0 ** 2 * w1 ** 2 * w2 ** 2)


def lin(c, x):
    return x[0] + c[0] * x[1] + c[1] * x[2]


def den(x):
    out = x[0] ** 2
    for c in CELLS:
        if c != (0, 0):
            out *= lin(c, x)
    return out


def vcross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


if __name__ == "__main__":
    S = PolynomialRing(QQ, "f,s,df,ds")
    f, s, df, ds = S.gens()
    print("(i) cell lines: orders in w of the coefficients of dw^k ds^(4-k), k = 0..4, and omega_4 at w = 0")
    for c in CELLS:
        P0, P1, vf = (-c[0], 1, 0), (-c[1], 0, 1), (1, 0, 0)
        x = [P0[i] + s * P1[i] + f * vf[i] for i in range(3)]
        dx = [P1[i] * ds + vf[i] * df for i in range(3)]
        num = N4(*(x + vcross(x, dx)))
        d = den(x)
        e = 2 if c == (0, 0) else 1
        assert d % f ** e == 0 and (d // f ** e) % f != 0
        orders, lead = [], {}
        for k in range(5):
            ck = num.coefficient({df: k, ds: 4 - k})
            o = 0
            while ck != 0 and ck % f == 0:
                ck //= f
                o += 1
            # upstairs df = 2 w dw, f = w^2: order of the coefficient of dw^k ds^(4-k) is 2*o + k - 2*e
            up = 2 * o + k - 2 * e if ck != 0 else None
            orders.append(up)
            if up == 0:
                lead[k] = (2 ** k * ck.subs({f: 0})) / (d // f ** e).subs({f: 0})
        assert all(o is None or o >= 0 for o in orders)
        print("   line", c, "orders", orders, " at w=0:",
              " + ".join("(%s) dw^%d ds^%d" % (factor(v), k, 4 - k) for k, v in sorted(lead.items())))

    print("(ii) double points: omega_4 = c * dw1^2 dw2^2 at the points above")
    S2 = PolynomialRing(QQ, "f1,f2,d1,d2")
    f1, f2, d1, d2 = S2.gens()
    count = 0
    for c, cc in itertools.combinations(CELLS, 2):
        if any(c in g and cc in g for g in GRID_LINES):
            continue
        X0 = cross((1, c[0], c[1]), (1, cc[0], cc[1]))
        third = next(v for v in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
                     if matrix(QQ, [[1, c[0], c[1]], [1, cc[0], cc[1]], list(v)]).det() != 0)
        M = matrix(QQ, [[1, c[0], c[1]], [1, cc[0], cc[1]], list(third)])
        v1 = M.solve_right(vector(QQ, [1, 0, 0]))
        v2 = M.solve_right(vector(QQ, [0, 1, 0]))
        x = [X0[i] + f1 * v1[i] + f2 * v2[i] for i in range(3)]
        dx = [v1[i] * d1 + v2[i] * d2 for i in range(3)]
        num = N4(*(x + vcross(x, dx)))
        d = den(x)
        unit = (d // (f1 * f2)).subs({f1: 0, f2: 0})
        assert unit != 0
        n = [num.coefficient({d1: k, d2: 4 - k}) for k in range(5)]
        assert n[0] % f1 == 0 and n[1] % f1 == 0 and n[3] % f2 == 0 and n[4] % f2 == 0
        cst = 16 * n[2].subs({f1: 0, f2: 0}) / unit
        assert cst != 0
        count += 1
        print("   L%s, L%s at %s: c = %s" % (c, cc, X0, cst))
    assert count == 12

    print("(iii) exceptional curves: omega_4 at t = 0 is c0(s) dt^4 in the chart l_P = t^2, l_Q = t^2 s^2")
    S3 = PolynomialRing(QQ, "t,s,dt,ds")
    t, s, dt, ds = S3.gens()
    for g in GRID_LINES:
        X0 = triple_point(g)
        third = next(v for v in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
                     if matrix(QQ, [[1, g[0][0], g[0][1]], [1, g[2][0], g[2][1]], list(v)]).det() != 0)
        M = matrix(QQ, [[1, g[0][0], g[0][1]], [1, g[2][0], g[2][1]], list(third)])
        vA = M.solve_right(vector(QQ, [1, 0, 0]))        # l_P(vA) = 1, l_Q(vA) = 0
        vB = M.solve_right(vector(QQ, [0, 1, 0]))
        A, B = t ** 2, t ** 2 * s ** 2
        x = [X0[i] + A * vA[i] + B * vB[i] for i in range(3)]
        dA, dB = 2 * t * dt, 2 * t * s ** 2 * dt + 2 * t ** 2 * s * ds
        dx = [vA[i] * dA + vB[i] * dB for i in range(3)]
        num = N4(*(x + vcross(x, dx)))
        d = den(x)
        od = 0
        while d % t == 0:
            d //= t
            od += 1
        coeffs = []
        for k in range(5):
            ck = num.coefficient({dt: 4 - k, ds: k})
            o = 0
            while ck != 0 and ck % t == 0:
                ck //= t
                o += 1
            coeffs.append((o - od, ck))
        assert [o for o, _ in coeffs] == [0, 1, 2, 3, 4], coeffs
        c0 = coeffs[0][1].subs({t: 0}) / d.subs({t: 0})
        print("   %s over %s: orders in t %s, c0(s) = %s" % (g, X0, [o for o, _ in coeffs], factor(c0)))
