# Census of the Kummer family on Km(E x E) (REPORT.md 4.1, corrected; PART2.md, section 2).
#
# The first version of this script (REPORT.md before the referee's correction) counted odd places on
# u = x(s) although every curve of the family factors through the degree-4 map
# w = x(2s) (translations by E[2]); Lemma 6 needs the count on the
# normalisation of the plane curve.  Here the curves are parametrised by w:
#     X = mu_T0(R_phi0(w)),  X' = mu_T1(R_phi1(w)),   R_phi(x(P)) = x(phi P),
# and for every curve the degree of w -> (X, X') onto its image is computed
# (gcd of the two fibre polynomials at two random rational values of w).  When
# the degree is 1, w is a birational parameter of the normalisation and b is the
# number of points of P^1_w (over Q(i)-bar) where the parity vector of the cell
# functions is not constant (Lemma 6).  Curves of degree > 1 are reported and
# handled separately (none are expected for coprime (phi0, phi1)).
#
# Run:  sage kummer_gauss.sage NMAX [all|none]
import sys, time, itertools

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
TWISTS = sys.argv[2] if len(sys.argv) > 2 else 'all'

K.<I> = QuadraticField(-1)
L.<x> = FunctionField(K)
RY.<Y> = L[]
M.<y> = L.extension(Y^2 - x^3 + x)
E = EllipticCurve(M, [-1, 0])
P = E(x, y)
Pi = E(-x, I * y)
U.<w> = K[]
FU = U.fraction_field()

_lat = {}
def lattes(beta):
    """x(beta P) as a rational function of w = x(P)."""
    beta = K(beta)
    if beta not in _lat:
        a, b = ZZ(beta[0]), ZZ(beta[1])
        Q = a * P + b * Pi
        X = L(Q[0])
        _lat[beta] = FU(U(X.numerator().list()) / U(X.denominator().list()))
    return _lat[beta]

MU = {'O': lambda f: f, 'T0': lambda f: -1 / f, 'T1': lambda f: (f + 1) / (f - 1),
      'Tm1': lambda f: (1 - f) / (1 + f)}
TESTS = {'a': lambda X, Xp: 2 * X - Xp - 1, 'b': lambda X, Xp: 2 * X - Xp,
         'c': lambda X, Xp: (X + Xp) / 2 - 1, 'd': lambda X, Xp: (X + Xp) / 2}   # actual factors of Proposition 4
CONF = {'a': '7b', 'b': '7d', 'c': '7g', 'd': '7a'}

def odd_part(g):
    r = U(1)
    for q, e in g.squarefree_decomposition():
        if e % 2 == 1:
            r *= q
    return r

def branch_count(funcs):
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

def map_degree(X, Xp):
    """Degree of w -> (X(w), X'(w)) onto its image (min over two test values)."""
    degs = []
    for w0 in (K(7) / 3, K(-11) / 5):
        try:
            f1 = X.numerator() - X(w0) * X.denominator()
            f2 = Xp.numerator() - Xp(w0) * Xp.denominator()
        except ZeroDivisionError:
            continue
        degs.append(gcd(f1, f2).degree())
    return min(degs) if degs else None

def degenerate(k, X, Xp):
    if k in ('a', 'b'):
        m, S, D = X, Xp - X, FU(1)
    else:
        m, S, D = (X + Xp) / 2, FU(1), (X - Xp) / 2
    cells = [m + i * S + j * D for i in (-1, 0, 1) for j in (-1, 0, 1)]
    if any(c == 0 for c in cells):
        return True
    return any(cells[a] == cells[b] for a in range(9) for b in range(a + 1, 9))

def gaussian_reps(nmax):
    elts = [K(a + b * I) for a in range(-7, 8) for b in range(-7, 8) if 0 < a * a + b * b <= nmax]
    units = [K(1), I, K(-1), -I]
    seen, reps = set(), []
    for p0 in elts:
        for p1 in elts:
            if p0.norm() + p1.norm() > nmax or K.ideal(p0, p1) != K.ideal(1):
                continue
            key = min((tuple((u_ * p0).list()), tuple((u_ * p1).list())) for u_ in units)
            if key not in seen:
                seen.add(key)
                reps.append((p0, p1))
    return reps

t0 = time.time()
reps = gaussian_reps(NMAX)
print(f"# NMAX = {NMAX}, twists = {TWISTS}: {len(reps)} elliptic subgroups")
hist = {k: {} for k in TESTS}
nondeg_deg = {}
hits = 0
for (p0, p1) in reps:
    for T0, T1 in (itertools.product(MU, MU) if TWISTS == 'all' else [('O', 'O')]):
        try:
            X = MU[T0](lattes(p0))
            Xp = MU[T1](lattes(p1))
        except ZeroDivisionError:
            continue
        cells = [X - 1, X, X + 1, Xp - 1, Xp, Xp + 1]
        if any(c == 0 for c in cells) or (X.numerator().degree() == 0 and X.denominator().degree() == 0):
            continue
        dg = map_degree(X, Xp)
        bB = branch_count(cells)
        for k, Ff in TESTS.items():
            F = Ff(X, Xp)
            if F == 0:
                continue
            bA = branch_count(cells + [F])
            hist[k][bA] = hist[k].get(bA, 0) + 1
            if bA <= 4 or dg != 1:
                deg = degenerate(k, X, Xp)
                hits += bA <= 4
                print(f"{'HIT' if bA <= 4 else 'NONBIR'} type {k} ({CONF[k]}): phi0={p0} phi1={p1} "
                      f"T=({T0},{T1}) map_degree={dg} b_B={bB} b_A={bA} degenerate={deg}", flush=True)
for k in TESTS:
    print(f"type {k} ({CONF[k]}): histogram of b_A on P^1_w:", sorted(hist[k].items()))
print(f"# {hits} hits; time {time.time() - t0:.1f}s")
