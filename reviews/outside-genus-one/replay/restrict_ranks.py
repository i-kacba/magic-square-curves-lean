"""Replay of Theorem G1E, control: restriction of the nine forms to the curves over each special line.

For a plane line l with a chart (w, t) in which (the curve upstairs over) l is w = 0 and t is a coordinate along it,
the restriction of eta to a curve C over l is h(t) dt^24, h = value at w = 0 of the coefficient of dt^24 (K = 0) in
the frame (dw, dt).  For the nine forms the common denominator is the same, so the vector (h_1..h_9) is, up to one
common factor, the vector of the w^T0 coefficients of the numerators.  By G1Z-1 (P2):
  genus 0 curves over l (alpha = 0, beta = 0: 64 conics each)   =>  all h_i = 0 (rank 0);
  genus 1 curves over l (centre line, 16 curves)                =>  h_i = c_i h  (rank <= 1).
Rank of the nine h_i as polynomials in t over Q is printed for the 13 special lines and two control lines."""
import flint

import mylib
import p1_regularity as P

WT, w, t = P.WT, P.w, P.t
one = P.one

LINES = [
    ('x=0 (corner)', 2, 0, w ** 2, t), ('x=1 (edge)', 2, 0, 1 + w ** 2, t), ('x=-1 (edge)', 2, 0, -1 + w ** 2, t),
    ('y=0 (corner)', 2, 0, t, w ** 2), ('y=1 (edge)', 2, 0, t, 1 + w ** 2), ('y=-1 (edge)', 2, 0, t, -1 + w ** 2),
    ('x+y=0 (CENTRE)', 2, 0, t, -t + w ** 2), ('x+y=2 (corner)', 2, 0, t, 2 - t + w ** 2),
    ('x+y=-2 (corner)', 2, 0, t, -2 - t + w ** 2),
    ('alpha=0 (y=x)', 1, 0, t, t + w), ('beta=0 (infinity)', 1, 1, one, t),
    ('alpha=beta (y=x+2)', 1, 0, t, t + 2 + w), ('alpha=-beta (y=x-2)', 1, 0, t, t - 2 + w),
    ('control y=3x+7', 1, 0, t, 3 * t + 7 + w), ('control y=-5x+2', 1, 0, t, -5 * t + 2 + w),
]


def restriction_numerator(Ak, D, chart):
    name, e, s, PX, PY = chart
    d = max(A.total_degree() for A in Ak if not A.is_zero())
    At = [P.homog_compose(A, d, PX, PY, s) if not A.is_zero() else WT.from_dict({}) for A in Ak]
    sx, gxw, gxt = P.dform(PX, s)
    sy, gyw, gyt = P.dform(PY, s)
    sig = sx
    # coefficient of dt^24 only: product of the dt-parts
    B0 = WT.from_dict({})
    for k in range(25):
        if not At[k].is_zero():
            B0 += At[k] * gxt ** k * gyt ** (24 - k)
    Dn = D ** 12
    Dt = P.homog_compose(Dn, Dn.total_degree(), PX, PY, s)
    shift = -s * d - 24 * sig + s * Dn.total_degree() - P.ordw(Dt)
    T0 = -shift
    o = P.ordw(B0)
    assert o is None or o >= T0, ('pole', name, o, T0)
    h = {}
    for (a, b), c in zip(B0.monoms(), B0.coeffs()):
        if a == T0:
            h[b] = int(c)
    return h


def rank_Q(vecs):
    keys = sorted(set(k for v in vecs for k in v))
    M = flint.fmpq_mat([[v.get(k, 0) for k in keys] for v in vecs]) if keys else None
    return 0 if M is None else M.rank()


def main():
    names, Qs = mylib.load_Q()
    A = mylib.A_polys(Qs)
    D = mylib.D_poly()
    for ch in LINES:
        hs = [restriction_numerator(Ak, D, ch) for Ak in A]
        print('%-22s rank of (h_1..h_9) over Q: %d   (non-zero h_i: %d)' % (ch[0], rank_Q(hs), sum(1 for h in hs if h)),
              flush=True)


if __name__ == '__main__':
    main()
