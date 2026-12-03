"""Lifts to the nine-square surface of the curves of genus <= 1 on the hourglass surface (PART3.md, section 2).

usage:  sage-python lift_graphs.py        (exact, over Q(sqrt 3); a few seconds)

The hourglass report (seven/hourglass/REPORT.md, section 2.3) lists the plane images of all curves
of geometric genus <= 1 on the hourglass surface that are fibres or sections of its two
fibrations: the lines m = 0, S = 0, D = 0, S + D = 0, the conic 4(S^2 + SD + D^2) = 3 m^2 and six
conics over Q(sqrt 3) forming the quartics Q_A, Q_B, Q_C.  For each of them, and for the mirror
images under D -> -D (the second hourglass), this script computes by Riemann-Hurwitz (Carlson,
Lemma 6.1) the number b of branch points, the rank r and the genus 1 + 2^(r-2)(b-4) of the
components of the preimage
  * on the hourglass surface (seven cells; must reproduce genus <= 1), and
  * on the nine-square surface.
Also printed: the multiplicities at the eight triple points.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import GF, QQ, PolynomialRing, QuadraticField, matrix  # noqa: E402

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
TRIPLE = {"A1": (0, 1, 0), "A2": (0, 0, 1), "B1": (0, 1, -1), "B2": (0, 1, 1),
          "O1": (1, 1, 0), "O2": (1, -1, 0), "O3": (1, 0, 1), "O4": (1, 0, -1)}
K = QuadraticField(3, "s3")
s3 = K.gen()
Rt = PolynomialRing(K, "t")
t = Rt.gen()
R3 = PolynomialRing(K, "m,S,D")
m, S, D = R3.gens()


def parametrise(F, pt):
    """Degree-2 parametrisation (polynomials in t) of the smooth conic F = 0 through the point pt, or the
    degree-1 parametrisation of a line."""
    if F.degree() == 1:
        co = [F.coefficient(v) for v in (m, S, D)]
        # two points on the line
        import itertools
        pts = []
        for v in itertools.product((0, 1, -1, 2), repeat=3):
            if any(v) and sum(c * x for c, x in zip(co, v)) == 0:
                if not pts or matrix(K, [pts[0], v]).rank() == 2:
                    pts.append(v)
            if len(pts) == 2:
                break
        return [Rt(pts[0][k]) + t * pts[1][k] for k in range(3)]
    assert F(*pt) == 0
    # lines through pt: pt + lam * (direction d0 + t * d1)
    basis = [v for v in [(1, 0, 0), (0, 1, 0), (0, 0, 1)] if matrix(K, [pt, v]).rank() == 2][:2]
    Rl = PolynomialRing(Rt, "lam")
    lam = Rl.gen()
    d = [basis[0][k] + t * basis[1][k] for k in range(3)]
    G = F(*[pt[k] + lam * d[k] for k in range(3)])
    c1, c2 = G[1], G[2]                    # G = c1*lam + c2*lam^2  (G[0] = 0)
    assert G[0] == 0
    # second intersection: lam = -c1/c2  ->  point c2*pt - c1*d
    return [c2 * pt[k] - c1 * d[k] for k in range(3)]


def genus_data(x, cells):
    forms = {c: x[0] + c[0] * x[1] + c[1] * x[2] for c in cells}
    deg = max(f.degree() for f in forms.values())
    irr = set()
    for f in forms.values():
        assert f != 0
        for g, e in f.factor():
            irr.add(g)
    vecs, b = [], 0
    for g in irr:
        v = [f.valuation(g) % 2 for f in forms.values()]
        if any(v):
            vecs.append(v)
            b += g.degree()
    vinf = [(deg - f.degree()) % 2 for f in forms.values()]
    if any(vinf):
        vecs.append(vinf)
        b += 1
    if not vecs:
        return 0, 0, None
    M = matrix(GF(2), vecs + [[1] * len(cells)])
    r = M.rank() - 1
    return b, r, 1 + 2 ** (r - 2) * (b - 4) if r >= 2 else 1 + (b - 4) * 2 ** r / 4


def mults(x):
    out = {}
    for name, P in TRIPLE.items():
        # multiplicity of the parametrised curve at P: number of parameter values mapping to P (with multiplicity)
        l1, l2 = [v for v in [(P[1], -P[0], 0), (P[2], 0, -P[0]), (0, P[2], -P[1])] if any(v)][:2]
        f1 = sum(c * xi for c, xi in zip(l1, x))
        f2 = sum(c * xi for c, xi in zip(l2, x))
        g = f1.gcd(f2)
        deg = max(xi.degree() for xi in x)
        at_inf = 1 if (f1.degree() < deg and f2.degree() < deg) else 0
        out[name] = g.degree() + at_inf
    return out


if __name__ == "__main__":
    hourglass = [c for c in CELLS if c not in ((1, -1), (-1, 1))]
    curves = [
        ("S = 0", S, None), ("D = 0", D, None), ("S + D = 0", S + D, None), ("S - D = 0", S - D, None),
        ("4(S^2+SD+D^2) = 3m^2", 4 * (S ** 2 + S * D + D ** 2) - 3 * m ** 2, (2, 1, 1)),
        ("C_A+: 2m^2 - 2SD = sqrt3 m(S-D)", 2 * m ** 2 - 2 * S * D - s3 * m * (S - D), (0, 1, 0)),
        ("C_A-: 2m^2 - 2SD = -sqrt3 m(S-D)", 2 * m ** 2 - 2 * S * D + s3 * m * (S - D), (0, 1, 0)),
        ("C_B+: 2m^2 + 2S(S+D) = sqrt3 m(2S+D)", 2 * m ** 2 + 2 * S * (S + D) - s3 * m * (2 * S + D), (0, 0, 1)),
        ("C_B-: 2m^2 + 2S(S+D) = -sqrt3 m(2S+D)", 2 * m ** 2 + 2 * S * (S + D) + s3 * m * (2 * S + D), (0, 0, 1)),
        ("C_C+: 2m^2 + 2D(S+D) = sqrt3 m(S+2D)", 2 * m ** 2 + 2 * D * (S + D) - s3 * m * (S + 2 * D), (0, 1, 0)),
        ("C_C-: 2m^2 + 2D(S+D) = -sqrt3 m(S+2D)", 2 * m ** 2 + 2 * D * (S + D) + s3 * m * (S + 2 * D), (0, 1, 0)),
    ]
    # mirror images under D -> -D (curves of the second hourglass)
    curves += [(name + "  [D -> -D]", F(m, S, -D), None if pt is None else (pt[0], pt[1], -pt[2]))
               for name, F, pt in curves[4:]]
    print("%-46s %-22s %-22s %s" % ("plane curve", "hourglass (b, r, g)", "nine squares (b, r, g)", "multiplicities > 0"))
    for name, F, pt in curves:
        if pt is not None:
            assert F(*pt) == 0, name
        x = parametrise(F, pt)
        assert F(*x) == 0
        cells7 = hourglass if "[D -> -D]" not in name else [c for c in CELLS if c not in ((1, 1), (-1, -1))]
        h = genus_data(x, cells7)
        n = genus_data(x, CELLS)
        mm = {k: v for k, v in mults(x).items() if v}
        print("%-46s %-22s %-22s %s" % (name, h, n, mm))
    print("(the centre line m = 0 is a cell line: 16 components of genus 1 on the nine-square surface, Carlson Prop. 6.2)")
