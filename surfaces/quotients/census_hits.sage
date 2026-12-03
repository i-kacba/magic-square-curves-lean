# Classification of the hits of kummer_gauss.sage (PART2.md, section 2).
# For every non-degenerate hit: implicit plane equation and its degree, field
# of definition, and for curves over Q an exact constant-class test on the
# birational parameter w (as in hits_obstruction.py): an even product of the
# seven cells that is a non-square rational constant times a square in Q(w)
# excludes rational boards with seven non-zero square cells on the curve.
#
# Run:  sage census_hits.sage kummer_gauss_N10.out
import sys, re, itertools

K.<I> = QuadraticField(-1)
L.<x> = FunctionField(K)
RY.<Y> = L[]
M.<y> = L.extension(Y^2 - x^3 + x)
E = EllipticCurve(M, [-1, 0])
P = E(x, y); Pi = E(-x, I * y)
U.<w> = K[]
FU = U.fraction_field()
UQ.<t> = QQ[]

def lattes(beta):
    a, b = ZZ(beta[0]), ZZ(beta[1])
    Q = a * P + b * Pi
    X = L(Q[0])
    return FU(U(X.numerator().list()) / U(X.denominator().list()))

MU = {'O': lambda f: f, 'T0': lambda f: -1 / f, 'T1': lambda f: (f + 1) / (f - 1),
      'Tm1': lambda f: (1 - f) / (1 + f)}
TESTS = {'a': lambda X, Xp: 2 * X - Xp - 1, 'b': lambda X, Xp: 2 * X - Xp,
         'c': lambda X, Xp: (X + Xp) / 2 - 1, 'd': lambda X, Xp: (X + Xp) / 2}

def toQ(f):
    n, d = f.numerator(), f.denominator()
    c = d.leading_coefficient(); n, d = n / c, d / c
    if any(K(co)[1] != 0 for co in n.list() + d.list()):
        return None
    return UQ([QQ(K(co)[0]) for co in n.list()]) / UQ([QQ(K(co)[0]) for co in d.list()])

def sq_class(f):
    """(squarefree integer constant, frozenset of odd monic irreducible factors) of f in Q(t)^*/squares."""
    const = QQ(1); odd = set()
    for part, sgn in ((f.numerator(), 1), (f.denominator(), -1)):
        fac = part.factor()
        const *= QQ(fac.unit())^sgn
        for p, e in fac:
            lc = p.leading_coefficient()
            const *= QQ(lc)^(e * sgn)
            if e % 2:
                odd.add(p / lc)
    return ZZ(const.numerator() * const.denominator()).squarefree_part(), frozenset(odd)

def obstruction(cells):
    cl = [sq_class(c) for c in cells]
    n = len(cells)
    for size in range(2, n + 1, 2):
        for T in itertools.combinations(range(n), size):
            odd = set()
            for k in T:
                odd.symmetric_difference_update(cl[k][1])
            if odd:
                continue
            c = prod(cl[k][0] for k in T)
            c = ZZ(c).squarefree_part()
            if c != 1:
                return T, c
    return None

RR2.<A, B> = K[]
def implicit(X, Xp):
    S3.<ww, aa, bb> = K[]
    f1 = S3(X.numerator()(ww)) - aa * S3(X.denominator()(ww))
    f2 = S3(Xp.numerator()(ww)) - bb * S3(Xp.denominator()(ww))
    r = f1.resultant(f2, ww)
    for g, e in r.factor():
        gg = RR2(g(0, A, B))
        # select the factor vanishing identically on the parametrisation
        if gg.degree() > 0 and gg(X, Xp) == 0:
            return gg
    return None

names = ['X-1', 'X', 'X+1', "X'-1", "X'", "X'+1", '7th']
seen_curves = {}
for line in open(sys.argv[1]):
    m = re.match(r"HIT type (\w) \((\w+)\): phi0=(.*) phi1=(.*) T=\((\w+),(\w+)\) map_degree=(\d+) b_B=(\d+) b_A=(\d+) degenerate=(\w+)", line)
    if not m or m.group(10) == 'True':
        continue
    k, conf, s0, s1, T0, T1, md, bB, bA, _ = m.groups()
    p0 = K(sage_eval(s0, locals={'I': I})); p1 = K(sage_eval(s1, locals={'I': I}))
    X = MU[T0](lattes(p0)); Xp = MU[T1](lattes(p1))
    g = implicit(X, Xp)
    key = (k, str(g))
    r = p1 / p0
    overQ = (r[1] == 0 or r[0] == 0)
    desc = f"{conf} (type {k}) phi=({p0}, {p1}) T=({T0},{T1}) b_B={bB} b_A={bA} deg={g.degree() if g else '?'}"
    if key in seen_curves:
        print(desc + f"  [same plane curve as #{seen_curves[key]}]")
        continue
    seen_curves[key] = len(seen_curves) + 1
    head = f"#{seen_curves[key]} {desc}  curve: {g}"
    if not overQ:
        print(head + "  -> defined over Q(i) only")
        continue
    Xq, Xpq = toQ(X), toQ(Xp)
    if Xq is None or Xpq is None:
        print(head + "  -> over Q, parameter not over Q: check by hand")
        continue
    cells = [Xq - 1, Xq, Xq + 1, Xpq - 1, Xpq, Xpq + 1, TESTS[k](Xq, Xpq)]
    ob = obstruction(cells)
    if ob:
        T, c = ob
        print(head + f"  -> over Q; obstruction: product of {[names[j] for j in T]} = {c} * square")
    else:
        print(head + "  -> over Q; NO constant-class obstruction  *** EXAMINE ***")
