# Classification of the curves of genus <= 1 with a constant axis class on the two-row
# seven-square surfaces 7a, 7b, 7d, 7g (PART2.md, Theorem 1).
#
# In mark coordinates (A, B) in E x E, E: y^2 = x^3 - x, the seventh cell is
# h = c1 x(A) + c2 x(B) + c3 (REPORT.md, Proposition 1). A curve of genus <= 1 with constant
# class lies over a translate T = p + {(alpha Q, beta Q)}, alpha, beta in Z[i], on which every
# local intersection number with Z = {h = 0} is even (PART2.md, Lemma 2). The Gauss-map count
# of PART2.md, Lemma 3 gives |alpha|^2 + |beta|^2 <= 8 - N (N = number of nodes of Z), and T
# must pass through a node of Z or a point of Z where Z is tangent to the direction
# (alpha : beta). This script enumerates all directions with |alpha|^2 + |beta|^2 <= 8, all
# such points (exactly, in number fields containing i), and decides evenness exactly from the
# divisor of g(Q) = h(x(A_p + alpha Q), x(B_p + beta Q)) in the function field of E.
#
# Usage: sage classify_translates.sage CONFIG     (CONFIG in 7a 7b 7d 7g)
import sys
from itertools import product
config = sys.argv[1]
H = {"7b": (2, -1, -1),            # rows {0,1}, seventh cell (-1,-1)
     "7d": (2, -1, 0),             # rows {0,1}, seventh cell (-1,0)
     "7a": (1/2, 1/2, 0),          # rows {-1,1} (columns, after S <-> D), seventh cell (0,0)
     "7g": (1/2, 1/2, 1)}          # rows {-1,1} (columns, after S <-> D), seventh cell (0,1)
c1, c2, c3 = [QQ(c) for c in H[config]]
NORMMAX = 8
K0.<I> = QuadraticField(-1)
G = [a + b*I for a in range(-3, 4) for b in range(-3, 4) if a*a + b*b <= NORMMAX]
seen, dirs = set(), []
for al, be in product(G, G):
    if (al == 0 and be == 0) or al.norm() + be.norm() > NORMMAX:
        continue
    if K0.ideal(al, be) != K0.ideal(1):
        continue
    key = "inf" if be == 0 else str(al/be)
    if key not in seen:
        seen.add(key)
        dirs.append((al, be))
NODES = [None] + [(e1, e2) for e1, e2 in product((0, 1, -1), repeat=2) if c1*e1 + c2*e2 + c3 == 0]
print(config, "h =", (c1, c2, c3), "| directions:", len(dirs), "| nodes of Z (None = (O,O)):", NODES,
      flush=True)

def absolute(K, polys):
    """Successively adjoin roots of the given polynomials (callables K -> poly) to K."""
    return K

def candidate_points(al, be):
    """Return list of (field La containing i, image of I, A, B) with A, B in E(La) or None=O."""
    out = []
    for nd in NODES:
        if nd is None:
            out.append((K0, I, None, None))
        else:
            out.append((K0, I, (K0(nd[0]), K0(0)), (K0(nd[1]), K0(0))))
    R.<x> = K0[]
    if be == 0 or al == 0:
        # tangent to a coordinate direction: the moving coordinate is 2-torsion
        for e in (0, 1, -1):
            xo = -(c1*e + c3)/c2 if be == 0 else -(c2*e + c3)/c1
            q = x^2 - (xo^3 - xo)
            for fac, _ in q.factor():
                if fac.degree() == 1:
                    La, Ia, yo = K0, I, -fac[0]/fac[1]
                else:
                    Lr = K0.extension(fac, 'w'); La = Lr.absolute_field('a')
                    _, to = La.structure(); Ia = to(Lr(I)); yo = to(Lr.gen())
                A, B = ((La(e), La(0)), (La(xo), yo)) if be == 0 else ((La(xo), yo), (La(e), La(0)))
                out.append((La, Ia, A, B))
        return out
    xb = -(c1*x + c3)/c2
    poly = R(c1^2*al^2*(x^3 - x) - c2^2*be^2*(xb^3 - xb))
    if poly == 0:
        # every point of Z satisfies the tangency equation: Z is a union of translates parallel
        # to (alpha:beta) and one other direction; a translate meets the parallel components not
        # at all (or equals one) and the others transversally, so only nodes are candidates
        print("    (Z splits into translates parallel to", (al, be), "): nodes only", flush=True)
        return out
    for fac, _ in poly.factor():
        if fac.degree() == 1:
            L1, I1, xa = K0, I, -fac[0]/fac[1]
        else:
            Lr = K0.extension(fac, 'u'); L1 = Lr.absolute_field('b')
            _, to = L1.structure(); I1 = to(Lr(I)); xa = to(Lr.gen())
        if xa^3 - xa == 0:
            continue                    # 2-torsion: a node, already listed
        S.<z> = L1[]
        for fq, _ in (z^2 - (xa^3 - xa)).factor():
            if fq.degree() == 1:
                La, Ia, xa2, ya = L1, I1, xa, -fq[0]/fq[1]
            else:
                Lr2 = L1.extension(fq, 'v'); La = Lr2.absolute_field('a')
                _, to2 = La.structure(); Ia = to2(Lr2(I1)); xa2 = to2(Lr2(xa)); ya = to2(Lr2.gen())
            ale = al[0] + al[1]*Ia; bee = be[0] + be[1]*Ia
            xbv = -(c1*xa2 + c3)/c2
            yb = -c1*ale*ya/(c2*bee)
            assert yb^2 == xbv^3 - xbv
            out.append((La, Ia, (xa2, ya), (xbv, yb)))
    return out

def odd_places_mod(La, Ia, A0, B0, al, be, nprimes=3):
    """Modular certificate: True if some split prime shows an odd multiplicity (then r > 0 in
    characteristic 0, since reduction can merge zeros but never splits one of even order);
    False if every tested prime shows only even multiplicities (inconclusive)."""
    f = La.defining_polynomial()
    tested = 0
    for q in primes(1000, 200000):
        if q % 4 != 1:
            continue
        if not f.change_ring(GF(q)).roots():
            continue
        Ps = [P for P in La.primes_above(q) if P.residue_class_degree() == 1]
        if not Ps:
            continue
        kres = La.residue_field(Ps[0])
        try:
            vals = [kres(Ia)] + ([] if A0 is None else [kres(A0[0]), kres(A0[1])]) + \
                   ([] if B0 is None else [kres(B0[0]), kres(B0[1])])
        except (ZeroDivisionError, ValueError, TypeError, ArithmeticError):
            continue
        Fq = GF(q)
        vals = [Fq(ZZ(v)) for v in vals]
        Fx.<X> = FunctionField(Fq)
        R.<Yv> = Fx[]
        M.<Y> = Fx.extension(Yv^2 - X^3 + X)
        EM = EllipticCurve(M, [-1, 0])
        Iq = M(vals[0])
        def gm(coeffs, P):
            a, b = ZZ(coeffs[0]), ZZ(coeffs[1])
            return a*P + b*EM(-P[0], Iq*P[1])
        try:
            PA = EM(0) if A0 is None else EM(M(vals[1]), M(vals[2]))
            k = 1 if A0 is None else 3
            PB = EM(0) if B0 is None else EM(M(vals[k]), M(vals[k+1]))
        except (TypeError, ValueError):
            continue
        Q = EM(X, Y)
        A = PA + gm(al, Q); B = PB + gm(be, Q)
        if A.is_zero() or B.is_zero():
            return None
        g = c1*A[0] + c2*B[0] + c3
        if g == 0:
            continue
        if any(e % 2 for p, e in g.divisor().list()):
            return True
        tested += 1
        if tested >= nprimes:
            return False
    return False

def odd_places(La, Ia, A0, B0, al, be):
    F.<X> = FunctionField(La)
    R.<Yv> = F[]
    M.<Y> = F.extension(Yv^2 - X^3 + X)
    EM = EllipticCurve(M, [-1, 0])
    def gm(coeffs, P):
        a, b = ZZ(coeffs[0]), ZZ(coeffs[1])
        return a*P + b*EM(-P[0], M(Ia)*P[1])
    Q = EM(X, Y)
    PA = EM(0) if A0 is None else EM(M(A0[0]), M(A0[1]))
    PB = EM(0) if B0 is None else EM(M(B0[0]), M(B0[1]))
    A = PA + gm(al, Q)
    B = PB + gm(be, Q)
    if A.is_zero() or B.is_zero():
        return None
    g = c1*A[0] + c2*B[0] + c3
    if g == 0:
        return "Z contains T"
    return sum(p.degree() for p, e in g.divisor().list() if e % 2)

found = []
found_full = []
for al, be in dirs:
    for La, Ia, A0, B0 in candidate_points(al, be):
        cert = odd_places_mod(La, Ia, A0, B0, al, be)
        r = "odd (modular certificate)" if cert else odd_places(La, Ia, A0, B0, al, be)
        tag = "   <== all intersections even: genus-1 lift" if r == 0 else ""
        print(f"  dir ({al}, {be}) |p| field degree {La.absolute_degree()} A={A0} B={B0}: odd places {r}{tag}",
              flush=True)
        if r == 0:
            found.append((al, be, La.defining_polynomial(), A0, B0))
            found_full.append((La, Ia, A0, B0, al, be))
print(config, "RESULT: translates with all intersections even:", len(found))
for f in found:
    print("   ", f)


# ---- plane images of the translates with all intersections even ----------------------------
ROWS01 = config in ("7b", "7d")
def implicit(La, Ia, A0, B0, al, be, dmax=6):
    F.<X> = FunctionField(La)
    R.<Yv> = F[]
    M.<Y> = F.extension(Yv^2 - X^3 + X)
    EM = EllipticCurve(M, [-1, 0])
    def gm(coeffs, P):
        a, b = ZZ(coeffs[0]), ZZ(coeffs[1])
        return a*P + b*EM(-P[0], M(Ia)*P[1])
    Q = EM(X, Y)
    PA = EM(0) if A0 is None else EM(M(A0[0]), M(A0[1]))
    PB = EM(0) if B0 is None else EM(M(B0[0]), M(B0[1]))
    XA = (PA + gm(al, Q))[0]; XB = (PB + gm(be, Q))[0]
    for d in range(1, dmax + 1):
        mons = [(i, j) for i in range(d + 1) for j in range(d + 1 - i)]
        comps = [[F(c) for c in (XA^i * XB^j).list()] for i, j in mons]
        den = lcm([c.denominator() for cc in comps for c in cc])
        polys = [[(c*den).numerator() for c in cc] for cc in comps]
        L0 = max(p.degree() for pp in polys for p in pp) + 1
        rows = [vector(La, [pp[0][k] if k <= pp[0].degree() else 0 for k in range(L0)] +
                           [pp[1][k] if k <= pp[1].degree() else 0 for k in range(L0)]) for pp in polys]
        K = matrix(La, rows).left_kernel()
        if K.dimension() > 0:
            v = K.basis()[0]
            return {mons[k]: v[k] for k in range(len(mons)) if v[k] != 0}
    return None

print("\nPLANE IMAGES (coordinates of the config table; rows {-1,1} configs in swapped coordinates)")
Rq.<mm, SS, DD> = QQ[]
CELLS = [mm + i*SS + j*DD for i in (-1, 0, 1) for j in (-1, 0, 1)]
COINC = [SS, DD, SS - DD, SS + DD, SS - 2*DD, SS + 2*DD, 2*SS - DD, 2*SS + DD]
for La, Ia, A0, B0, al, be in found_full:
    f = implicit(La, Ia, A0, B0, al, be)
    tag = "[through (O,O): relation curve, class varies]" if (A0 is None and B0 is None) else "[class constant]"
    if f is None:
        print(f"  dir ({al}, {be}) base A={A0} B={B0} {tag}: no relation of degree <= 6 found", flush=True)
        continue
    c0 = list(f.values())[0]
    if not all((c/c0) in QQ for c in f.values()):
        print(f"  dir ({al}, {be}) base A={A0} B={B0} {tag}: plane curve not defined over Q", flush=True)
        continue
    d = max(i + j for i, j in f)
    XAh, XBh = (mm, mm + SS) if ROWS01 else (mm - SS, mm + SS)
    Fh = sum(QQ(c/c0) * XAh^i * XBh^j * DD^(d - i - j) for (i, j), c in f.items())
    Fh = (Fh / Fh.content()).numerator() if Fh.content() != 0 else Fh
    Fh = Rq(Fh * lcm([QQ(c).denominator() for c in Fh.coefficients()]))
    Fh = Fh // gcd(Fh.coefficients())
    degen = Fh.degree() == 1 and any(Fh.divides(l) for l in CELLS + COINC)
    F100 = Fh(1, 0, 0)
    print(f"  dir ({al}, {be}) base A={A0} B={B0} {tag}: {Fh} = 0 over Q"
          f"{'  DEGENERATE' if degen else ''}; F(1,0,0) = {F100}"
          f" ({'fails the 2-adic filter' if F100 % 8 else 'F(1,0,0) = 0 mod 8: full ball test needed'})", flush=True)
