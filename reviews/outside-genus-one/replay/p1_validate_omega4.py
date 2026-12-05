"""Validation of p1_regularity.check_form on Carlson's omega_4 (trivial character, regular on V~:
Carlson, and our carlson/v2_differential.py).  Expected: all orders >= 0 at the 18 divisors.
Controls that must fail: omega_4 / l for a cell form l, and omega_4 * (an extra 1/beta-type pole)."""
import flint
import p1_regularity as P

XYPQ = flint.fmpz_mpoly_ctx.get(('x', 'y', 'p', 'q'), 'lex')
x, y, p, q = XYPQ.gens()
# (E, alpha, beta) scaled by 2: (x + y, y - x, 2); d(.) = (p + q, q - p, 0)   [p = dx, q = dy]
X0 = (x + y, y - x, 2 * XYPQ.from_dict({(0, 0, 0, 0): 1}))
dX0 = (p + q, q - p, XYPQ.from_dict({}))
def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
w0, w1, w2 = cross(X0, dX0)
E, al, be = X0
Nt = (E**2 * w0**4 - al**2 * w1**4 - be**2 * w2**4 - 3 * (al**2 + be**2) * w1**2 * w2**2
      - 4 * al * be * w1 * w2 * (w1**2 + w2**2) + 3 * E**2 * w1**2 * w2**2)
def ell(i, j):
    return E + i * al + j * be
den = E ** 2
for i in (-1, 0, 1):
    for j in (-1, 0, 1):
        if (i, j) != (0, 0):
            den = den * ell(i, j)

def split(num, m):
    """num in (x,y,p,q) homogeneous of degree m in (p,q) -> list over k of coeff of p^k q^(m-k) in XY."""
    out = [dict() for _ in range(m + 1)]
    for mon, c in zip(num.monoms(), num.coeffs()):
        a, b, i, j = mon
        assert i + j == m, mon
        out[i][(a, b)] = out[i].get((a, b), 0) + int(c)
    return [P.mylib.XY.from_dict(d) for d in out]

def to_xy(f):
    d = {}
    for mon, c in zip(f.monoms(), f.coeffs()):
        assert mon[2] == 0 and mon[3] == 0
        d[(mon[0], mon[1])] = int(c)
    return P.mylib.XY.from_dict(d)

denxy = to_xy(den)
cases = [('omega_4', split(Nt, 4), denxy, 4),
         ('omega_4^6 (degree 24)', split(Nt ** 6, 24), denxy ** 6, 24),
         ('CONTROL omega_4 / l_(1,0)  [y]', split(Nt, 4), denxy * to_xy(ell(1, 0)), 4),
         ('CONTROL omega_4 * (x - 3)  [pole at infinity]', split(Nt * (x - 3), 4), denxy, 4)]
for name, Ak, Dn, m in cases:
    worst = 0
    rows = []
    for ch in P.CHARTS:
        v = P.check_form(Ak, Dn, m, ch)
        mn = min(t for t in v if t is not None)
        worst = min(worst, mn)
        rows.append('%s:%d' % (ch[0], mn))
    print(name, '->', 'REGULAR' if worst >= 0 else 'NOT REGULAR (min %d)' % worst)
    print('   ', '; '.join(rows))
