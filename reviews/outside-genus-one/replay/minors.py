"""Replay of Theorem G1E: rows (N; N_x + u N_y; N_u) of the nine tensors on a line y = c1 x + c0 and combinations of their
3x3 minors M = det((N; a; b) C) for integer 9x3 matrices C (own seed, own range).  Exact over Z."""
import random

import flint

import mylib

X1 = flint.fmpz_mpoly_ctx.get(('x',), 'lex')
XU = flint.fmpz_mpoly_ctx.get(('x', 'u'), 'lex')
DEGU = 71
DEGX = 233


def my_C(seed=8675309, rng=25, n=3, nt=9):
    R = random.Random(seed)
    return [[[R.randint(-rng, rng) for _ in range(3)] for _ in range(nt)] for _ in range(n)]


_A_CACHE = {}


def get_A(names=None, perturb=None):
    key = (tuple(names) if names else None, perturb)
    if key not in _A_CACHE:
        nm, Qs = mylib.load_Q(names=names)
        if perturb:
            ti, k, ab, delta = perturb
            Qs[ti][k][ab] = Qs[ti][k].get(ab, 0) + delta
        A = mylib.A_polys(Qs)
        Ax = [[a.derivative('x') for a in row] for row in A]
        Ay = [[a.derivative('y') for a in row] for row in A]
        _A_CACHE[key] = (A, Ax, Ay)
    return _A_CACHE[key]


def to_line(P, c1, c0):
    """P(x, c1 x + c0) as a dict {x-power: int}."""
    if P.is_zero():
        return {}
    xg, = X1.gens()
    Q = P.compose(xg, c1 * xg + c0, ctx=X1)
    return {m[0]: int(c) for m, c in zip(Q.monoms(), Q.coeffs())}


def rows_on_line(c1, c0, AA=None):
    """Rows as lists over tensors of XU mpolys: N = sum_k A_k u^(24-k), a = sum_k (A_k,x + u A_k,y) u^(24-k),
    b = sum_k (24-k) A_k u^(23-k)."""
    A, Ax, Ay = AA if AA is not None else get_A()
    rows = ([], [], [])
    for i in range(len(A)):
        dN, da, db = {}, {}, {}
        for k in range(25):
            e = 24 - k
            for p, c in to_line(A[i][k], c1, c0).items():
                dN[(p, e)] = dN.get((p, e), 0) + c
                if e:
                    db[(p, e - 1)] = db.get((p, e - 1), 0) + e * c
            for p, c in to_line(Ax[i][k], c1, c0).items():
                da[(p, e)] = da.get((p, e), 0) + c
            for p, c in to_line(Ay[i][k], c1, c0).items():
                da[(p, e + 1)] = da.get((p, e + 1), 0) + c
        for r, d in zip(rows, (dN, da, db)):
            r.append(XU.from_dict({k: v for k, v in d.items() if v}))
    return rows


def minors(rows, Cs):
    out = []
    nt = len(rows[0])
    zero = XU.from_dict({})
    for C in Cs:
        G = [[None] * 3 for _ in range(3)]
        for r in range(3):
            for c in range(3):
                s = zero
                for i in range(nt):
                    if C[i][c]:
                        s = s + C[i][c] * rows[r][i]
                G[r][c] = s
        d = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
             - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
             + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]))
        out.append(d)
    return out


def ucoeffs(M):
    """M in XU -> list over i = 0..DEGU of lists of ints (coefficients in x, length DEGX + 1)."""
    out = [[0] * (DEGX + 1) for _ in range(DEGU + 1)]
    for (a, i), c in zip(M.monoms(), M.coeffs()):
        assert a <= DEGX and i <= DEGU, ('degree', a, i)
        out[i][a] = int(c)
    return out


def special_points(c1, c0):
    """The 12 affine special points of y = c1 x + c0 as (name, numerator, denominator) with den > 0."""
    from fractions import Fraction as Fr
    pts = []
    def add(name, num, den):
        assert den != 0, ('line parallel to', name)
        f = Fr(num, den)
        pts.append((name, f))
    for k in (0, 1, -1):
        add('x=%d' % k, k, 1)
    for k in (0, 1, -1):
        add('y=%d' % k, k - c0, c1)
    for k in (0, 2, -2):
        add('x+y=%d' % k, k - c0, 1 + c1)
    add('alpha=0', c0, 1 - c1)            # y = x
    add('alpha=beta', 2 - c0, c1 - 1)     # y = x + 2
    add('alpha=-beta', -2 - c0, c1 - 1)   # y = x - 2
    return pts
