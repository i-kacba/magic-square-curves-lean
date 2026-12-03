# Rationality check for the hits of kummer_gauss.sage (REPORT.md, Section 4.1).
#
# A curve Γ_{φ0,φ1} (with 2-torsion twists) is defined over Q iff φ1/φ0 is in
# Q or iQ (complex conjugation maps (φ0 : φ1) to (conj φ0 : conj φ1), and
# (φ0 : φ1) ~ (φ0 : -φ1) give the same plane curve).  For those, the cells are
# in Q(u).  A rational point with seven non-zero squares (times a common factor)
# needs every ratio of two of the seven cells to be a square at that point.  If
# some ratio is c * (square in Q(u)) with c not a rational square, no rational
# value of u gives a board with the seven cells square ("constant-class
# obstruction").  The script prints, for each hit read from a kummer_gauss
# output file, the field of definition and the first obstructing pair.
#
# Run:  sage kummer_hits_overQ.sage <kummer_gauss output file>
import sys, re

K.<I> = QuadraticField(-1)
L.<x> = FunctionField(K)
RY.<Y> = L[]
M.<y> = L.extension(Y^2 - x^3 + x)
E = EllipticCurve(M, [-1, 0])
P = E(x, y); Pi = E(-x, I * y)
U.<u> = K[]
UQ.<v> = QQ[]
FU = U.fraction_field()

def lattes2(beta):
    a, b = ZZ(beta[0]), ZZ(beta[1])
    Q = 2 * (a * P + b * Pi)
    X = L(Q[0])
    return U(X.numerator().list()) / U(X.denominator().list())

MU = {'O': lambda f: f, 'T0': lambda f: -1 / f, 'T1': lambda f: (f + 1) / (f - 1),
      'Tm1': lambda f: (1 - f) / (1 + f)}
tests = {'a': lambda X, Xp: 2 * X - Xp - 1, 'b': lambda X, Xp: 2 * X - Xp,
         'c': lambda X, Xp: (X + Xp) / 2 - 1, 'd': lambda X, Xp: (X + Xp) / 2}

def toQ(f):
    n, d = f.numerator(), f.denominator()
    c = d.leading_coefficient()
    n, d = n / c, d / c
    if any(K(co)[1] != 0 for co in n.list() + d.list()):
        return None
    return UQ([QQ(K(co)[0]) for co in n.list()]) / UQ([QQ(K(co)[0]) for co in d.list()])

def constant_class(r):
    """If r = c * square in Q(v), return c (squarefree integer); else None."""
    fac = r.numerator().factor() / r.denominator().factor() if False else None
    num, den = r.numerator(), r.denominator()
    c = num.leading_coefficient() / den.leading_coefficient()
    for g in (num, den):
        for p, e in g.factor():
            if e % 2:
                return None
    return c.squarefree_part()

hits = []
for line in open(sys.argv[1]):
    mobj = re.match(r"HIT type (\w): phi0=(.*) phi1=(.*) T=\((\w+),(\w+)\) b_B=(\d+) b_A=(\d+) degenerate=(\w+)", line)
    if mobj:
        hits.append(mobj.groups())
RR2.<XX, YY> = K[]
def plane_curve(X, Xp):
    """Implicit equation of the image of u -> (X, X') (affine X = middle of first
    progression / d, X' = second), the irreducible factor vanishing on it."""
    S2.<uu, A, B> = K[]
    n1, d1 = X.numerator(), X.denominator()
    n2, d2 = Xp.numerator(), Xp.denominator()
    f1 = S2(n1(uu)) - A * S2(d1(uu))
    f2 = S2(n2(uu)) - B * S2(d2(uu))
    r = f1.resultant(f2, uu)
    for g, e in r.factor():
        gg = RR2(g(0, XX, YY))
        if gg.degree() > 0:
            # check it vanishes on the curve at a random point
            t0 = K(17) / 5
            if gg(X(t0), Xp(t0)) == 0:
                return gg
    return None

seen = set()
curves = {}
for (k, p0, p1, T0, T1, bB, bA, deg) in hits:
    if deg == 'True' or (k, p0, p1, T0, T1) in seen:
        continue
    seen.add((k, p0, p1, T0, T1))
    p0, p1 = K(sage_eval(p0, locals={'I': I})), K(sage_eval(p1, locals={'I': I}))
    ratio = p1 / p0
    overQ = ratio[1] == 0 or ratio[0] == 0
    X0 = MU[T0](FU(lattes2(p0)))
    Xp0 = MU[T1](FU(lattes2(p1)))
    g = plane_curve(X0, Xp0)
    gdeg = g.degree() if g is not None else '?'
    msg = f"type {k} (phi0, phi1) = ({p0}, {p1}) T = ({T0}, {T1}) b_B = {bB} b_A = {bA}; plane curve of degree {gdeg}: {g}; "
    if not overQ:
        print(msg + "plane curve defined over Q(i), not over Q")
        continue
    X = MU[T0](FU(lattes2(p0)))
    Xp = MU[T1](FU(lattes2(p1)))
    cells = [X - 1, X, X + 1, Xp - 1, Xp, Xp + 1, tests[k](X, Xp)]
    cq = [toQ(c) for c in cells]
    if any(c is None for c in cq):
        print(msg + "over Q but this parametrisation has coefficients in Q(i); check by hand")
        continue
    found = None
    for a in range(7):
        for b in range(a + 1, 7):
            c = constant_class(cq[a] / cq[b])
            if c is not None and c != 1:
                found = (a, b, c)
                break
        if found:
            break
    names = ['X-1', 'X', 'X+1', "X'-1", "X'", "X'+1", 'F']
    if found:
        a, b, c = found
        print(msg + f"over Q; constant-class obstruction: {names[a]}/{names[b]} = {c} * square")
    else:
        print(msg + "over Q; NO constant-class obstruction -- examine")
