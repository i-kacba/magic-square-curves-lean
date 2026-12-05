"""Replay of Theorem G1E, part 2: regularity of the nine tensors on V~, by direct valuation.

For each of the 18 divisors that can carry a pole or ramification (9 cell lines, line at infinity, 8 exceptional
divisors of the blow-up at the triple points) we choose an explicit local parametrisation x = PX/w^s, y = PY/w^s of
the generic point of that divisor UPSTAIRS (w a uniformiser on the cover: the base equation of the divisor is
w^e, e = 2 if the cover ramifies there, else 1), t a coordinate along it.  We pull eta back to the frame
(dw, dt) and compute, exactly over Z with t generic, ord_w of every coefficient of dw^K dt^(24-K).
eta is regular at the generic point of the divisor iff all these orders are >= 0 (no other criterion is used).

Usage: python3 p1_regularity.py [--perturb=name:k:a,b:delta ...]   e.g. --perturb=pp_2:10:13,23:1
"""
import sys
import time

import flint

import mylib

WT = flint.fmpz_mpoly_ctx.get(('w', 't'), 'lex')
XYZ = flint.fmpz_mpoly_ctx.get(('x', 'y', 'z'), 'lex')
w, t = WT.gens()
one = WT.from_dict({(0, 0): 1})

# (name, e, s, PX, PY):  x = PX / w^s, y = PY / w^s
CHARTS = [
    ('cell x=0', 2, 0, w ** 2, t),
    ('cell x=1', 2, 0, 1 + w ** 2, t),
    ('cell x=-1', 2, 0, -1 + w ** 2, t),
    ('cell y=0', 2, 0, t, w ** 2),
    ('cell y=1', 2, 0, t, 1 + w ** 2),
    ('cell y=-1', 2, 0, t, -1 + w ** 2),
    ('cell x+y=0', 2, 0, t, -t + w ** 2),
    ('cell x+y=2', 2, 0, t, 2 - t + w ** 2),
    ('cell x+y=-2', 2, 0, t, -2 - t + w ** 2),
    ('line at infinity', 1, 1, one, t),                 # x = 1/w, y = t/w
    ('exc (0,0)', 2, 0, w ** 2, w ** 2 * t),
    ('exc (1,1)', 2, 0, 1 + w ** 2, 1 + w ** 2 * t),
    ('exc (-1,-1)', 2, 0, -1 + w ** 2, -1 + w ** 2 * t),
    ('exc (-1,1)', 2, 0, -1 + w ** 2, 1 + w ** 2 * t),
    ('exc (1,-1)', 2, 0, 1 + w ** 2, -1 + w ** 2 * t),
    ('exc inf dir(1,0)', 2, 2, one, t * w ** 2),        # x = 1/w^2, y = t
    ('exc inf dir(0,1)', 2, 2, t * w ** 2, one),        # x = t, y = 1/w^2
    ('exc inf dir(1,-1)', 2, 2, one, t * w ** 2 - 1),   # x = 1/w^2, y = t - 1/w^2
]


def ordw(p):
    if p.is_zero():
        return None
    return min(m[0] for m in p.monoms())


def homog_compose(A, d, PX, PY, s):
    """A(PX/w^s, PY/w^s) * w^(s d) as a polynomial in (w, t) (A of total degree <= d)."""
    if s == 0:
        return A.compose(PX, PY, ctx=WT)
    terms = {}
    for (i, j), c in zip(A.monoms(), A.coeffs()):
        terms[(i, j, d - i - j)] = int(c)
    Ah = XYZ.from_dict(terms)
    return Ah.compose(PX, PY, w ** s, ctx=WT)


def dform(P, s):
    """x = P / w^s: dx = w^(-sigma) (g_w dw + g_t dt); returns (sigma, g_w, g_t)."""
    Pw = P.derivative('w')
    Pt = P.derivative('t')
    if s == 0:
        return 0, Pw, Pt
    return s + 1, w * Pw - s * P, w * Pt


def lin_powers(gw, gt, n):
    """[ (gw dw + gt dt)^k as list over i of coeff of dw^i dt^(k-i) ] for k = 0..n."""
    out = [[one]]
    for k in range(1, n + 1):
        prev = out[-1]
        cur = [WT.from_dict({}) for _ in range(k + 1)]
        for i, c in enumerate(prev):
            cur[i] += c * gt
            cur[i + 1] += c * gw
        out.append(cur)
    return out


def check_form(Ak, Dn, m, chart):
    """eta = sum_k Ak[k] dx^k dy^(m-k) / Dn (Ak, Dn fmpz_mpoly in (x, y)).  Returns the list over K of
    ord_w of the coefficient of dw^K dt^(m-K) of the pull-back (None for a zero coefficient)."""
    name, e, s, PX, PY = chart
    d = max(A.total_degree() for A in Ak if not A.is_zero())
    At = [homog_compose(A, d, PX, PY, s) if not A.is_zero() else WT.from_dict({}) for A in Ak]
    sx, gxw, gxt = dform(PX, s)
    sy, gyw, gyt = dform(PY, s)
    assert sx == sy
    sig = sx
    Px = lin_powers(gxw, gxt, m)
    Py = lin_powers(gyw, gyt, m)
    B = [WT.from_dict({}) for _ in range(m + 1)]
    for k in range(m + 1):
        if At[k].is_zero():
            continue
        px, py = Px[k], Py[m - k]
        for i, a in enumerate(px):
            if a.is_zero():
                continue
            for j, b in enumerate(py):
                if b.is_zero():
                    continue
                B[i + j] += At[k] * (a * b)
    dD = Dn.total_degree()
    Dt = homog_compose(Dn, dD, PX, PY, s)
    shift = -s * d - m * sig + s * dD - ordw(Dt)
    vals = []
    for K in range(m + 1):
        o = ordw(B[K])
        vals.append(None if o is None else o + shift)
    return vals


def check_tensor(Ak, chart, D):
    return check_form(Ak, D ** 12, 24, chart)


def main(argv):
    names, Qs = mylib.load_Q()
    perturb = []
    for a in argv:
        if a.startswith('--perturb='):
            nm, k, ab, delta = a.split('=', 1)[1].split(':')
            i = names.index(nm)
            aa, bb = map(int, ab.split(','))
            Qs[i][int(k)][(aa, bb)] = Qs[i][int(k)].get((aa, bb), 0) + int(delta)
            perturb.append((nm, int(k), (aa, bb), int(delta)))
    print('perturbations:', perturb or 'none')
    A = mylib.A_polys(Qs)
    D = mylib.D_poly()
    print('max total degree of A_k per tensor:', [max(a.total_degree() for a in Ak if not a.is_zero()) for Ak in A])
    print('max y-degree of A_k per tensor:', [max(a.degrees()[1] for a in Ak if not a.is_zero()) for Ak in A])
    worst = 0
    t0 = time.time()
    for ch in CHARTS:
        row = []
        for ti, Ak in enumerate(A):
            vals = check_tensor(Ak, ch, D)
            mn = min(v for v in vals if v is not None)
            row.append(mn)
            worst = min(worst, mn)
        print('%-20s e=%d  min ord_w per tensor: %s   (%.0fs)' % (ch[0], ch[1], row, time.time() - t0), flush=True)
    print('VERDICT:', 'REGULAR (all orders >= 0 at all 18 divisors)' if worst >= 0 else 'NOT REGULAR (min order %d)' % worst)


if __name__ == '__main__':
    main(sys.argv[1:])
