"""Exact local images of the square-class map on the seven-square configurations.

For a cell set A and a place v, Loc_v(A) is the set of vectors (class of l_c(P) in Q_v*/Q_v*^2)_{c in A},
modulo the diagonal, for P in P^2(Q_v) with l_c(P) != 0 for all c in A.  The twist X_A^d
(d_c x_c^2 = l_c) has a Q_v-point with all A-entries non-zero iff the class vector of d lies in Loc_v(A);
since Loc_v is a union of images of open sets, such points can moreover be chosen with all nine entries
non-zero and pairwise distinct.

* v = infinity: sign vectors of the regions of the real arrangement (complete: the number of regions of a
  projective arrangement of 7 lines with t3 triple points is 22 - t3, checked).
* v = p (any prime; used for p = 2, 3): recursion on p-adic discs of the three affine charts of P^2(Z_p).
  On a disc, a form l = a x + b y + g takes the values l(centre) + p^n' Z_p (n' = n + min v(a), v(b)).
  Its class is constant once n' - v(l(centre)) >= 1 (p odd) or >= 3 (p = 2); the form is "free" when
  0 lies in its image (then every class occurs).  A disc whose forms are all constant or free is final if
  at most one form is free (that coordinate takes every class), or if the free forms pass through a
  common rational point of the disc (a crossing point of the arrangement): then two independent free
  forms take every pair of classes, and three concurrent ones l3 = alpha l1 + beta l2 take exactly the
  triples (c1, c2, c3) with Hilbert symbol (alpha c1 c3, beta c2 c3)_p = 1 (the conic
  alpha c1 X^2 + beta c2 Y^2 = c3 Z^2 has a point with XYZ != 0), using that p^(2k)-multiples stay in the
  disc's lattice of values.  Otherwise the disc is split.
* 5 <= p <= PMAX: twists d with d_c in <-1, 2, 3> are p-adic units; X^d has a Q_p-point iff some point of
  P^2(F_p) has Legendre pattern chi(l_c) = chi(d_c) (up to a global sign) on the cells it does not lie on
  (Hensel; the forms through it are free, the Hilbert condition is automatic for units at odd p).
* p > 343: every unit twist has Q_p-points (Weil: #X~(F_p) >= p^2 + 1 - 78 p, at most 264(p+1) points lie
  over the cell lines or on exceptional curves; see REPORT.md).
"""
import itertools
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campedelli import CELLS, IDX, mask, cells_of, det3, form  # noqa: E402


def vp(n, p):
    if n == 0:
        return 10**9
    n = abs(n)
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def legendre(a, p):
    a %= p
    return pow(a, (p - 1) // 2, p) == 1


# ---- square classes of Q_p as small integers --------------------------------------------------
def cls(x, p):
    """Class of the non-zero rational x in Q_p*/Q_p*^2, as a canonical integer representative."""
    x = Fraction(x)
    num, den = x.numerator, x.denominator
    v = vp(num, p) - vp(den, p)
    u_num = num // p ** vp(num, p)
    u_den = den // p ** vp(den, p)
    if p == 2:
        u = (u_num * pow(u_den, -1, 8)) % 8   # u_den odd: inverse mod 8 = itself mod 8
        return (2 if v % 2 else 1) * (u if u <= 3 else u - 8)  # representatives +-1, +-3, +-2, +-6
    else:
        sq = legendre(u_num * u_den, p)
        n = 1 if sq else nonresidue(p)
        return (p if v % 2 else 1) * n


_NR = {}


def nonresidue(p):
    if p not in _NR:
        _NR[p] = next(a for a in range(2, p) if not legendre(a, p))
    return _NR[p]


def all_classes(p):
    if p == 2:
        return [1, -1, 3, -3, 2, -2, 6, -6]
    n = nonresidue(p)
    return [1, n, p, n * p]


def cmul(a, b, p):
    return cls(a * b, p)


def hilbert(a, b, p):
    """Hilbert symbol (a, b)_p for non-zero integers a, b; returns +1 or -1."""
    al, be = vp(a, p), vp(b, p)
    u, v = a // p ** al, b // p ** be
    if p != 2:
        e = (p - 1) // 2
        s = (-1) ** (al * be * e)
        if be % 2 and not legendre(u, p):
            s = -s
        if al % 2 and not legendre(v, p):
            s = -s
        return s
    eps = lambda w: ((w - 1) // 2) % 2  # noqa: E731
    om = lambda w: ((w * w - 1) // 8) % 2  # noqa: E731
    return (-1) ** ((eps(u) * eps(v) + al * om(v) + be * om(u)) % 2)


def normalise(vec, p):
    """Divide a class vector by its first entry (mod diagonal)."""
    c0 = vec[0]
    return tuple(cls(c * c0, p) for c in vec)


# ---- charts --------------------------------------------------------------------------------------
def chart_forms(A, k):
    """Forms l_c in the chart where coordinate k = 1, as (alpha, beta, gamma) in the two free coordinates."""
    out = []
    for c in A:
        f = form(c)  # coefficients of (m, S, D)
        free = [i for i in range(3) if i != k]
        out.append((f[free[0]], f[free[1]], f[k]))
    return out


def chart_point(Q, k):
    """Chart coordinates of the rational point Q (tuple of 3 integers) in chart k, or None."""
    if Q[k] == 0:
        return None
    free = [i for i in range(3) if i != k]
    return (Fraction(Q[free[0]], Q[k]), Fraction(Q[free[1]], Q[k]))


CROSSINGS = None


def crossing_points(A):
    """Rational points where >= 2 cell lines of A meet, with the cells through them."""
    pts = {}
    for c1, c2 in itertools.combinations(A, 2):
        a, b = form(c1), form(c2)
        Q = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
        g = math.gcd(math.gcd(Q[0], Q[1]), Q[2])
        Q = tuple(x // g for x in Q)
        if Q[0] < 0 or (Q[0] == 0 and (Q[1] < 0 or (Q[1] == 0 and Q[2] < 0))):
            Q = tuple(-x for x in Q)
        pts[Q] = [c for c in A if sum(x * y for x, y in zip(form(c), Q)) == 0]
    return pts


def in_disc(xy, a, b, n, p):
    x, y = xy
    for z, cz in ((x, a), (y, b)):
        if z.denominator % p == 0:
            return False
        zz = (z.numerator * pow(z.denominator, -1, p ** max(n, 1))) % (p ** max(n, 1))
        if n > 0 and (zz - cz) % p ** n != 0:
            return False
    return True


def loc_padic(A, p, maxdepth=40):
    A = list(A)
    k7 = len(A)
    result = set()
    thr = 3 if p == 2 else 1
    cross = crossing_points(A)
    classes = all_classes(p)
    stats = {"discs": 0, "final": 0}

    def rec(k, forms, a, b, n):
        stats["discs"] += 1
        assert n <= maxdepth, ("depth", k, a, b, n)
        status = []
        undetermined = False
        for (al, be, ga) in forms:
            val = al * a + be * b + ga
            if al == 0 and be == 0:
                status.append(("det", cls(ga, p)))
                continue
            nl = n + min(vp(al, p), vp(be, p))
            v = vp(val, p)
            if v >= nl:
                status.append(("free", None))
            elif nl - v >= thr:
                status.append(("det", cls(val, p)))
            else:
                status.append(("und", None))
                undetermined = True
        free = [i for i, s in enumerate(status) if s[0] == "free"]
        if not undetermined and len(free) <= 1:
            stats["final"] += 1
            base = [s[1] for s in status]
            if not free:
                result.add(normalise(base, p))
            else:
                for c in classes:
                    base[free[0]] = c
                    result.add(normalise(base, p))
            return
        if not undetermined and len(free) in (2, 3):
            fc = [A[i] for i in free]
            for Q, through in cross.items():
                if set(fc) <= set(through) and len(through) == len(fc):
                    xy = chart_point(Q, k)
                    if xy is not None and in_disc(xy, a, b, n, p):
                        stats["final"] += 1
                        base = [s[1] for s in status]
                        if len(free) == 2:
                            for c1 in classes:
                                for c2 in classes:
                                    base[free[0]], base[free[1]] = c1, c2
                                    result.add(normalise(base, p))
                        else:
                            # l3 = alpha l1 + beta l2 (as forms in m, S, D)
                            f1, f2, f3 = (form(A[i]) for i in free)
                            # solve f3 = alpha f1 + beta f2 over Q
                            al = be = None
                            for r1 in range(3):
                                for r2 in range(3):
                                    dd = f1[r1] * f2[r2] - f1[r2] * f2[r1]
                                    if dd != 0:
                                        al = Fraction(f3[r1] * f2[r2] - f3[r2] * f2[r1], dd)
                                        be = Fraction(f1[r1] * f3[r2] - f1[r2] * f3[r1], dd)
                                        break
                                if al is not None:
                                    break
                            assert all(f3[i] == al * f1[i] + be * f2[i] for i in range(3))
                            alz = al.numerator * al.denominator
                            bez = be.numerator * be.denominator
                            for c1 in classes:
                                for c2 in classes:
                                    for c3 in classes:
                                        if hilbert(alz * c1 * c3, bez * c2 * c3, p) == 1:
                                            base[free[0]], base[free[1]], base[free[2]] = c1, c2, c3
                                            result.add(normalise(base, p))
                        return
        for da in range(p):
            for db in range(p):
                rec(k, forms, a + da * p ** n, b + db * p ** n, n + 1)

    for k in range(3):
        forms = chart_forms(A, k)
        # chart k: coordinate k = 1, the other two in Z_p.  (Overlaps between charts are harmless.)
        rec(k, forms, 0, 0, 0)
    return result, stats


def loc_real(A):
    """Sign vectors (mod global sign) of the regions of the real arrangement of the lines of A."""
    A = list(A)
    found = set()
    R = 24
    for m in range(-R, R + 1):
        for S in range(-R, R + 1):
            for D in range(-R, R + 1):
                vals = [m + c[0] * S + c[1] * D for c in A]
                if 0 in vals:
                    continue
                s = tuple(1 if v > 0 else -1 for v in vals)
                found.add(tuple(x * s[0] for x in s))
    t3 = sum(1 for Q, th in crossing_points(A).items() if len(th) == 3)
    assert len(found) == 22 - t3, (len(found), 22 - t3)
    return found


def loc_units_small(A, p):
    """Legendre patterns (mod global sign, as tuples of +-1 with first entry +1) achievable at p >= 5
    by unit twists."""
    A = list(A)
    pats = set()
    pts = [(1, s, d) for s in range(p) for d in range(p)] + [(0, 1, d) for d in range(p)] + [(0, 0, 1)]
    for P in pts:
        vals = [(P[0] + c[0] * P[1] + c[1] * P[2]) % p for c in A]
        zero = [i for i, v in enumerate(vals) if v == 0]
        base = [0 if v == 0 else (1 if legendre(v, p) else -1) for v in vals]
        for signs in itertools.product((1, -1), repeat=len(zero)):
            vec = list(base)
            for i, s in zip(zero, signs):
                vec[i] = s
            pats.add(tuple(x * vec[0] for x in vec))
    return pats


if __name__ == "__main__":
    from campedelli import load_configurations
    confs = load_configurations(7)
    for name in sorted(confs):
        A = [tuple(c) for c in confs[name]["cells"]]
        for p in (2, 3):
            res, st = loc_padic(A, p)
            print(name, p, len(res), st)
        print(name, "real regions", len(loc_real(A)))
