"""Genus-one sextics with B = 0, case S3 (PART2.md, section 6): finite-field scan.

Lemma S of PART2.md: if a plane sextic of geometric genus one has even contact with three cell
lines c1, c2, c3 of one class, then in coordinates with l_c1 = x^2, l_c2 = y^2, l_c3 = z^2 on the
normalisation E, the curve is the image of a plane cubic E' under (x:y:z) -> (x^2:y^2:z^2), and
every other cell form becomes a diagonal conic Q_c = a x^2 + b y^2 + c z^2 (a, b, c fixed by the
grid).  B = 0 for a seven-cell set A containing c1, c2, c3 means: the four conics Q_c, c in A minus
{c1, c2, c3}, are all totally tangent to the cubic E' (contact divisor 2D on E').

Scan over F_p: cubics F with F|Q_1 a square are F = R(G^2) + Q_1 L (G a binary cubic on the
parametrised conic Q_1, L a linear form, R a fixed lift); test whether F|Q_2, F|Q_3, F|Q_4 are
squares; keep the smooth cubics.  Every smooth genus-one solution over Q-bar defined over a number
field in which p has a degree-one prime reduces to such an F_p-solution.

Run: .venv/bin/python -I search/low-degree/sextic_s3_scan.py [p ...]   (minutes; numpy)
Writes search/low-degree/sextic_s3_scan_p<p>.json.
"""
import itertools
import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from patterns import configurations  # noqa: E402

MONO3 = [(a, b, 3 - a - b) for a in range(3, -1, -1) for b in range(3 - a, -1, -1)]  # 10 cubic monomials


def coords_in_basis(c, basis):
    """(a, b, c) with (1, i, j)_c = a v1 + b v2 + c v3 (exact rationals)."""
    import sympy as sp
    M = sp.Matrix([[1, b[0], b[1]] for b in basis]).T
    sol = M.LUsolve(sp.Matrix([1, c[0], c[1]]))
    return [Fraction(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in sol]


def modp(q, p):
    return (q.numerator % p) * pow(q.denominator % p, -1, p) % p


def conic_point(coef, p):
    a, b, c = coef
    for x in range(p):
        for y in range(p):
            for z in range(p):
                if (x, y, z) != (0, 0, 0) and (a * x * x + b * y * y + c * z * z) % p == 0:
                    return (x, y, z)
    return None


def conic_param(coef, p):
    """Quadratic forms (X(s,t), Y(s,t), Z(s,t)) as coefficient arrays [s^2, st, t^2] parametrising
    the smooth diagonal conic a x^2 + b y^2 + c z^2 = 0 over F_p."""
    a, b, c = coef
    P = conic_point(coef, p)
    diag = [a, b, c]
    # direction vectors V = s e_u + t e_w with P not in span(e_u, e_w)
    for uu, ww in ((0, 1), (0, 2), (1, 2)):
        other = 3 - uu - ww
        if P[other] % p != 0:
            break
    # X = Q(V) P - 2 B(P, V) V, with Q(V) = d_u s^2 + d_w t^2, B(P,V) = d_u P_u s + d_w P_w t
    out = []
    for k in range(3):
        coeffs = [0, 0, 0]  # s^2, st, t^2
        coeffs[0] += diag[uu] * P[k]
        coeffs[2] += diag[ww] * P[k]
        if k == uu:
            coeffs[0] -= 2 * diag[uu] * P[uu]
            coeffs[1] -= 2 * diag[ww] * P[ww]
        if k == ww:
            coeffs[1] -= 2 * diag[uu] * P[uu]
            coeffs[2] -= 2 * diag[ww] * P[ww]
        out.append([x % p for x in coeffs])
    return out


def polymul(a, b, p):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % p
    return r


def restriction_matrix(param, p):
    """7 x 10 matrix: cubic monomial -> binary sextic (coefficients s^6 .. t^6) on the conic."""
    X, Y, Z = param
    cols = []
    for (e1, e2, e3) in MONO3:
        poly = [1]
        for _ in range(e1):
            poly = polymul(poly, X, p)
        for _ in range(e2):
            poly = polymul(poly, Y, p)
        for _ in range(e3):
            poly = polymul(poly, Z, p)
        cols.append(poly)
    return np.array(cols, dtype=np.int64).T % p   # 7 x 10


def solve_mod_p(M, rhs, p):
    """A particular solution x of M x = rhs (mod p), M full row rank; Gaussian elimination."""
    M = [list(map(int, row)) + [int(r)] for row, r in zip(M, rhs)]
    rows, cols = len(M), len(M[0]) - 1
    piv = []
    r = 0
    for c in range(cols):
        pr = next((i for i in range(r, rows) if M[i][c] % p), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    x = [0] * cols
    for i, c in enumerate(piv):
        x[c] = M[i][cols]
    return x


def lift_matrix(Rm, p):
    """10 x 7 right inverse of the 7 x 10 restriction matrix."""
    cols = []
    for k in range(7):
        e = [0] * 7
        e[k] = 1
        cols.append(solve_mod_p(Rm, e, p))
    return np.array(cols, dtype=np.int64).T % p


def sqrt_table(p):
    t = {}
    for x in range(p):
        t.setdefault(x * x % p, x)
    return t


def is_square_sextic(f, p, sq):
    """Vectorised exact test: rows of f (N x 7, coefficients of s^6..t^6) that are squares of
    binary cubics over F_p (or identically zero)."""
    N = f.shape[0]
    res = np.zeros(N, dtype=bool)
    sqarr = np.full(p, -1, dtype=np.int64)
    for k, v in sq.items():
        sqarr[k] = v
    inv2 = pow(2, -1, p)
    for rev in (False, True):
        g = f[:, ::-1] if rev else f
        lead = g[:, 0]
        r = sqarr[lead]
        ok = (lead != 0) & (r >= 0)
        g3 = r
        inv = np.array([pow(int(x), -1, p) if x else 0 for x in range(p)], dtype=np.int64)[(2 * g3) % p]
        g2 = g[:, 1] * inv % p
        g1 = (g[:, 2] - g2 * g2) % p * inv % p
        g0 = (g[:, 3] - 2 * g1 * g2) % p * inv % p
        ok &= (g[:, 4] - (g1 * g1 + 2 * g0 * g2)) % p == 0
        ok &= (g[:, 5] - 2 * g0 * g1) % p == 0
        ok &= (g[:, 6] - g0 * g0) % p == 0
        res |= ok
    zero = (f % p == 0).all(axis=1)
    rest = ~res & ~zero & (f[:, 0] == 0) & (f[:, 6] == 0)
    # rare: both ends vanish; test by brute force evaluation-free factor check
    for idx in np.nonzero(rest)[0]:
        res[idx] = slow_is_square([int(x) for x in f[idx]], p)
    return res | zero


def slow_is_square(f, p):
    # strip common powers of s and t (f = s^a t^b h), each power must be even and h a square
    a = 0
    while a < 7 and f[a] == 0:
        a += 1
    b = 0
    while b < 7 and f[6 - b] == 0:
        b += 1
    if a + b > 6:
        return True
    if a % 2 or b % 2:
        return False
    h = f[a:7 - b]
    n = len(h) - 1
    if n % 2:
        return False
    sq = sqrt_table(p)
    if h[0] not in sq or h[0] == 0:
        return False
    for sign in (1, -1):
        g = [sign * sq[h[0]] % p]
        inv = pow(2 * g[0] % p, -1, p)
        for k in range(1, n // 2 + 1):
            acc = h[k] - sum(g[i] * g[k - i] for i in range(1, k))
            g.append(acc * inv % p)
        sqr = polymul(g, g, p)
        if all((x - y) % p == 0 for x, y in zip(sqr, h)):
            return True
    return False


def cubic_singular(F, p):
    """Is the plane cubic sum F_k m_k singular over F_{p^2}?  (brute force over F_p and F_{p^2})."""
    # partial derivatives as functions on points; check F_p points first, then F_{p^2} via pairs
    def ev(F, P):
        return sum(int(c) * pow(P[0], e[0], p) * pow(P[1], e[1], p) * pow(P[2], e[2], p) for c, e in zip(F, MONO3)) % p
    def partial(P, k):
        s = 0
        for c, e in zip(F, MONO3):
            if e[k] > 0:
                ee = list(e)
                ee[k] -= 1
                s += int(c) * e[k] * pow(P[0], ee[0], p) * pow(P[1], ee[1], p) * pow(P[2], ee[2], p)
        return s % p
    pts = [(1, y, z) for y in range(p) for z in range(p)] + [(0, 1, z) for z in range(p)] + [(0, 0, 1)]
    for P in pts:
        if ev(F, P) == 0 and all(partial(P, k) == 0 for k in range(3)):
            return True
    # No F_p-rational singular point.  An irreducible singular cubic has a rational singular point,
    # so the remaining singular cubics are reducible: a line and a smooth conic meeting in
    # conjugate points (about 2p + 2 points) or three conjugate lines (at most one point).  Both
    # fall outside the Hasse interval |N - p - 1| <= 2 sqrt(p) for p >= 7.
    N = sum(1 for P in pts if ev(F, P) == 0)
    return (N - p - 1) ** 2 > 4 * p


def scan(A, basis, p):
    others = [c for c in A if c not in basis]
    conics = []
    for c in others:
        co = coords_in_basis(c, basis)
        if any(x.denominator % p == 0 for x in co):
            return None
        conics.append([modp(x, p) for x in co])
    # a coefficient that is non-zero over Q but zero mod p: bad prime for this basis
    for c, cm in zip(others, conics):
        co = coords_in_basis(c, basis)
        if any(x != 0 and v == 0 for x, v in zip(co, cm)):
            return None
    return scan_conics(conics, p)


def rank2_coeffs(F, cm, p):
    """For a rank-2 diagonal conic cm (one zero coefficient), vectorised test that its two lines
    X = +-t Y (t^2 = tau) meet the cubics F (N x 10) with even total contact: F vanishes at the
    vertex and F|line = u * c * (linear)^2, i.e. the discriminant of F|line / u vanishes in F_p[t]."""
    z = cm.index(0)
    xy = [k for k in range(3) if k != z]
    a, b = cm[xy[0]], cm[xy[1]]
    tau = (-b) * pow(a, -1, p) % p
    N = F.shape[0]
    # c_k = (A_k, B_k): coefficient of u^k v^(3-k) as A + B t
    A = np.zeros((N, 4), dtype=np.int64)
    Bv = np.zeros((N, 4), dtype=np.int64)
    for idx, e in enumerate(MONO3):
        eX, eY, eZ = e[xy[0]], e[xy[1]], e[z]
        k = eX + eY
        if eX == 0:
            A[:, k] += F[:, idx]
        elif eX == 1:
            Bv[:, k] += F[:, idx]
        elif eX == 2:
            A[:, k] += F[:, idx] * tau
        else:
            Bv[:, k] += F[:, idx] * tau
    A %= p
    Bv %= p
    ok = (A[:, 0] == 0) & (Bv[:, 0] == 0)
    # h = c1 v^2 + c2 u v + c3 u^2; disc = c2^2 - 4 c1 c3 in F_p[t]
    def mul(a1, b1, a2, b2):
        return (a1 * a2 + b1 * b2 * tau) % p, (a1 * b2 + a2 * b1) % p
    d1a, d1b = mul(A[:, 2], Bv[:, 2], A[:, 2], Bv[:, 2])
    d2a, d2b = mul(A[:, 1], Bv[:, 1], A[:, 3], Bv[:, 3])
    da = (d1a - 4 * d2a) % p
    db = (d1b - 4 * d2b) % p
    nonzero = ((A[:, 1:] != 0) | (Bv[:, 1:] != 0)).any(axis=1)
    return ok & (da == 0) & (db == 0) & nonzero


def scan_conics(conics, p):
    """All smooth cubics over F_p (projectively) totally tangent to the given diagonal conics
    (coefficient triples mod p; rank 3, or rank 2 = a pair of lines through a coordinate point)."""
    full = [cm for cm in conics if all(x != 0 for x in cm)]
    pairs = [cm for cm in conics if sum(1 for x in cm if x == 0) == 1]
    assert len(full) + len(pairs) == len(conics) and full
    conics = full
    params = [conic_param(cm, p) for cm in conics]
    Rs = [restriction_matrix(pr, p) for pr in params]
    lift = lift_matrix(Rs[0], p)                    # 10 x 7
    q1 = conics[0]
    # Q1 * L for linear L = (l0 x + l1 y + l2 z): cubic coefficient vectors
    Q1L = []
    for k in range(3):
        v = [0] * 10
        quad = {(2, 0, 0): q1[0], (0, 2, 0): q1[1], (0, 0, 2): q1[2]}
        for e, c in quad.items():
            ee = list(e)
            ee[k] += 1
            v[MONO3.index(tuple(ee))] = (v[MONO3.index(tuple(ee))] + c) % p
        Q1L.append(v)
    Q1L = np.array(Q1L, dtype=np.int64)            # 3 x 10
    sq = sqrt_table(p)
    nonres = next(a for a in range(2, p) if a not in sq)
    sols = []
    # G: binary cubic (4 coefficients) up to sign and scaling; G^2 sextic coefficients
    Gs = np.array(list(itertools.product(range(p), repeat=4)), dtype=np.int64)
    Gs = Gs[(Gs != 0).any(axis=1)]
    G2 = np.zeros((len(Gs), 7), dtype=np.int64)
    for i in range(4):
        for j in range(4):
            G2[:, i + j] = (G2[:, i + j] + Gs[:, i] * Gs[:, j]) % p
    base = G2 @ lift.T % p                          # N x 10 cubics restricting to G^2 on Q1
    Ls = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int64)
    for L in Ls:
        F = (base + (L @ Q1L) % p) % p
        ok = np.ones(len(F), dtype=bool)
        for R in Rs[1:]:
            f = F @ R.T % p
            # totally tangent = square up to a constant: f or (non-residue) * f is a square
            ok &= is_square_sextic(f, p, sq) | is_square_sextic(f * nonres % p, p, sq)
            if not ok.any():
                break
        for cm in pairs:
            if not ok.any():
                break
            ok &= rank2_coeffs(F, cm, p)
        for idx in np.nonzero(ok)[0]:
            sols.append(tuple(int(x) for x in F[idx]))
    # normalise projectively and drop singular cubics
    uniq = set()
    for F in sols:
        lead = next(x for x in F if x)
        inv = pow(lead, -1, p)
        uniq.add(tuple(x * inv % p for x in F))
    smooth = [F for F in uniq if not cubic_singular(F, p)]
    return {'candidates': len(uniq), 'smooth': smooth}


def main():
    primes = [int(x) for x in sys.argv[1:]] or [7]
    for p in primes:
        out = []
        for name, A, _ in configurations():
            if len(A) != 7:
                continue
            for basis in itertools.combinations(A, 3):
                M = [(1, c[0], c[1]) for c in basis]
                det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                       + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
                if det == 0:
                    continue  # concurrent cells cannot be three even lines of one class
                res = scan(A, basis, p)
                if res is None:
                    continue
                out.append({'config': name, 'basis': [list(c) for c in basis],
                            'candidates': res['candidates'], 'smooth': [list(F) for F in res['smooth']]})
                print(p, name, basis, 'candidates', res['candidates'], 'smooth', len(res['smooth']), flush=True)
        with open(os.path.join(HERE, 'sextic_s3_scan_p%d.json' % p), 'w') as fh:
            json.dump(out, fh, indent=1)
        print('p', p, 'bases scanned', len(out), 'with smooth solutions', sum(1 for o in out if o['smooth']))


if __name__ == '__main__' and not (len(sys.argv) > 1 and sys.argv[1] == '--one'):
    main()


def scan_one(name, basis, primes):
    """Scan a single (configuration, basis) at several primes; used to follow up candidates."""
    A = [c for n, c, _ in configurations() if n == name][0]
    out = {}
    for p in primes:
        res = scan(A, tuple(tuple(b) for b in basis), p)
        out[p] = None if res is None else {'candidates': res['candidates'], 'smooth': [list(F) for F in res['smooth']]}
        print(name, basis, p, None if res is None else (res['candidates'], len(res['smooth'])), flush=True)
    return out


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == '--one':
    name = sys.argv[2]
    basis = json.loads(sys.argv[3])
    primes = [int(x) for x in sys.argv[4:]]
    res = scan_one(name, basis, primes)
    with open(os.path.join(HERE, 'sextic_s3_followup_%s.json' % name), 'w') as fh:
        json.dump({str(k): v for k, v in res.items()}, fh, indent=1)
