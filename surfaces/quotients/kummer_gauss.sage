# Pull-back test on the Kummer structure of the six-square configurations
# II and XIII (two parallel full progressions), REPORT.md section 3.
#
# Setting.  If the six cells of B are two parallel progressions with common
# difference d (a linear form), put X = (middle of first progression)/d and
# X' = (middle of second)/d.  The six cells are d(X + j), d(X' + j), j = -1, 0, 1,
# and X_B is birational to Km(E x E), E : y^2 = x^3 - x, through
# (Q, Q') -> (X, X') = (x(2Q), x(2Q')).  The seventh cell of the four
# seven-square configurations containing such a B is (up to the factor d)
#     A1 (Bremner's type):  F_a = 2X - X' - 1    (X = middle row)
#     A2:                   F_b = 2X - X'
#     A7:                   F_c = X + X' - 2     (X, X' = the two outer columns)
#     A8:                   F_d = X + X'
# Curves tested: for an elliptic subgroup Z0 = {(phi0 s, phi1 s)} of E x E
# (phi0, phi1 coprime Gaussian integers, up to a common unit) and T0, T1 in
# E[2], the rational curve  u = x(s) -> (X, X') = (mu_T0(x(2 phi0 s)), mu_T1(x(2 phi1 s))).
# With T0 = T1 = O these are the images of all symmetric elliptic curves
# (rational curves of X_B); otherwise images of translates (genus <= 1 on X_B).
# For every curve we compute b_B and b_A: the number of points of P^1_u at which
# the parity vector (ord of the six, resp. seven, cell functions mod 2) is not
# constant.  Components of the preimage in X_A have genus <= 1 iff b_A <= 4
# (REPORT.md, Lemma 6).
#
# Run:  sage kummer_gauss.sage [NMAX]    (default NMAX = 20: N(phi0) + N(phi1) <= NMAX)
import sys, time, itertools

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20
TWISTS = (sys.argv[2] if len(sys.argv) > 2 else 'all')   # 'all' or 'none' (only T0 = T1 = O)

K.<I> = QuadraticField(-1)
L.<x> = FunctionField(K)
RY.<Y> = L[]
M.<y> = L.extension(Y^2 - x^3 + x)
E = EllipticCurve(M, [-1, 0])
P = E(x, y)
Pi = E(-x, I * y)
U.<u> = K[]

_lat = {}
def lattes2(beta):
    """x(2 beta P) as a rational function of u = x(P)."""
    beta = K(beta)
    if beta not in _lat:
        a, b = ZZ(beta[0]), ZZ(beta[1])
        Q = 2 * (a * P + b * Pi)
        X = L(Q[0])
        _lat[beta] = U(X.numerator().list()) / U(X.denominator().list())
    return _lat[beta]

FU = U.fraction_field()
MU = {'O': lambda f: f,
      'T0': lambda f: -1 / f,
      'T1': lambda f: (f + 1) / (f - 1),
      'Tm1': lambda f: (1 - f) / (1 + f)}

def valuations(funcs):
    """Points of P^1 (as (factor or 'inf', degree)) with their valuation vectors."""
    facs = {}
    for f in funcs:
        for part in (f.numerator(), f.denominator()):
            for p, _ in part.factor():
                facs[p.monic()] = p.degree()
    out = []
    for p, d in facs.items():
        out.append((p, d, [f.numerator().valuation(p) - f.denominator().valuation(p) if True else 0
                           for f in funcs]))
    out.append(('inf', 1, [f.denominator().degree() - f.numerator().degree() for f in funcs]))
    return out

def vval(f, p):
    n, dd = f.numerator(), f.denominator()
    def v(g):
        k = 0
        while g % p == 0:
            g = g // p
            k += 1
        return k
    return v(n) - v(dd)

def odd_part(g):
    """Product of the irreducible factors of g occurring to an odd power (via square-free decomposition)."""
    r = U(1)
    for q, e in g.squarefree_decomposition():
        if e % 2 == 1:
            r *= q
    return r

def branch_count(funcs):
    """Number of points of P^1 where the valuation vector of funcs is not constant mod 2."""
    f1 = funcs[0]
    acc = U(1)
    for f in funcs[1:]:
        r = f / f1
        acc = acc.lcm(odd_part(r.numerator()) * odd_part(r.denominator()))
    b = acc.degree()
    vec = [(f.denominator().degree() - f.numerator().degree()) % 2 for f in funcs]
    if len(set(vec)) > 1:
        b += 1
    return b

def branch_count_slow(funcs):
    facs = {}
    for f in funcs:
        for part in (f.numerator(), f.denominator()):
            if part.degree() > 0:
                for p, _ in part.factor():
                    facs[p.monic()] = p.degree()
    b = 0
    for p, d in facs.items():
        vec = [vval(f, p) % 2 for f in funcs]
        if len(set(vec)) > 1:
            b += d
    vec = [(f.denominator().degree() - f.numerator().degree()) % 2 for f in funcs]
    if len(set(vec)) > 1:
        b += 1
    return b

def board(k, X, Xp):
    """(m, S, D) of the board as rational functions (types a, b: rows; c, d: columns)."""
    if k in ('a', 'b'):
        return X, Xp - X, FU(1)           # rows i = 0, 1:  m = X, S = X' - X, D = 1
    return (X + Xp) / 2, FU(1), (X - Xp) / 2   # columns j = +1, -1: S = 1

def board_degenerate(k, X, Xp):
    """True if the curve lies in the locus of boards with a repeated or zero entry."""
    m, S, D = board(k, X, Xp)
    cells = [m + i * S + j * D for i in (-1, 0, 1) for j in (-1, 0, 1)]
    if any(c == 0 for c in cells):
        return True
    return any(cells[a] == cells[b] for a in range(9) for b in range(a + 1, 9))

def gaussian_reps(nmax):
    """Pairs (phi0, phi1), coprime, N0 + N1 <= nmax, up to a common unit."""
    elts = [K(a + b * I) for a in range(-6, 7) for b in range(-6, 7) if 0 < a * a + b * b <= nmax]
    units = [K(1), I, K(-1), -I]
    seen = set()
    reps = []
    for p0 in elts:
        for p1 in elts:
            if p0.norm() + p1.norm() > nmax:
                continue
            g = K.ideal(p0, p1)
            if g != K.ideal(1):
                continue
            key = min((tuple((w * p0).list()), tuple((w * p1).list())) for w in units)
            if key in seen:
                continue
            seen.add(key)
            reps.append((p0, p1))
    return reps

if True:
    t0 = time.time()
    reps = gaussian_reps(NMAX)
    print(f"# NMAX = {NMAX}: {len(reps)} elliptic subgroups (phi0 : phi1), 16 two-torsion twists each")
    tests = {'a': lambda X, Xp: 2 * X - Xp - 1, 'b': lambda X, Xp: 2 * X - Xp,
             'c': lambda X, Xp: X + Xp - 2, 'd': lambda X, Xp: X + Xp}
    hist = {k: {} for k in tests}
    hits = []
    for (p0, p1) in reps:
        for T0, T1 in (itertools.product(MU, MU) if TWISTS == 'all' else [('O', 'O')]):
            X = MU[T0](FU(lattes2(p0)))
            Xp = MU[T1](FU(lattes2(p1)))
            if X.numerator().degree() == 0 and X.denominator().degree() == 0:
                continue
            cells = [X - 1, X, X + 1, Xp - 1, Xp, Xp + 1]
            if any(c == 0 for c in cells):
                continue
            bB = branch_count(cells)
            for k, Ffun in tests.items():
                F = Ffun(X, Xp)
                if F == 0:
                    continue
                bA = branch_count(cells + [F])
                hist[k][bA] = hist[k].get(bA, 0) + 1
                if bA <= 4:
                    deg = board_degenerate(k, X, Xp)
                    hits.append((k, p0, p1, T0, T1, bB, bA, deg))
                    print(f"HIT type {k}: phi0={p0} phi1={p1} T=({T0},{T1}) b_B={bB} b_A={bA}"
                          f" degenerate={deg}", flush=True)
    for k in tests:
        print(f"type {k}: histogram of b_A:", sorted(hist[k].items()))
    print(f"# {len(hits)} hits; time {time.time() - t0:.1f}s")
