# Constant classes for two INTERSECTING complete lines (PART3.md, Theorem 1).
#
# Configuration A (seven kept cells), complete lines L1 != L2 meeting in the kept cell c0.
# Line L: middle form M_L, step form d_L; its mark has normalised abscissa X_L = M_L/d_L on
# E: y^2 = x^3 - x (after twisting by the class of d_L). If both classes are constant along a
# curve C of genus <= 1, the two marks map C onto a translate T = p + {(alpha Q, beta Q)} of
# E x E (mark coordinates A for L1, B for L2; REPORT.md Prop. 1 / PART2 Prop. 1.3), and every
# remaining kept cell c must have even valuations on T. The plane point is
#     P(X1, X2) = v1 x v2,  v_k = M_k - X_k d_k  (coefficient vectors),
# bilinear in (X1, X2); c0(P) = const (X1 + j1)(X2 + j2) has an even divisor on E x E, so the
# parity of c/c0 on T is that of l_c(x(A), x(B)), l_c(X1, X2) = c . (v1 x v2) of bidegree (1,1).
# Its zero curve Z_c is as in PART2 Lemma 1.5: T.Z_c <= 16 - 2N_c, and T must pass through a node
# of Z_c or a point where Z_c is tangent to (alpha : beta) (or the two points of Z_c over x = oo
# when l_c has an XY term). We enumerate directions with |alpha|^2 + |beta|^2 <= 8, generate the
# candidate translates from one remaining cell with non-degenerate Z_c, and test evenness of every
# remaining cell (modular certificate for odd, exact divisor for even), then implicitise.
#
# Usage: sage classify_pairs.sage CONFIG        (CONFIG in 7a .. 7h; pairs up to the stabiliser)
import sys
from itertools import product, combinations
config = sys.argv[1]
RELEASED = {"7a": [(-1,0),(1,0)], "7b": [(-1,-1),(-1,0)], "7c": [(-1,0),(0,-1)], "7d": [(-1,-1),(-1,1)],
            "7e": [(-1,-1),(0,1)], "7f": [(-1,-1),(1,1)], "7g": [(-1,0),(0,0)], "7h": [(-1,-1),(0,0)]}
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
KEPT = [c for c in CELLS if c not in RELEASED[config]]
def vec(c): return vector(QQ, [1, c[0], c[1]])
LINES = {}
for i in (-1, 0, 1):
    LINES[f"row{i}"] = ([(i, j) for j in (-1, 0, 1)], vector(QQ, [1, i, 0]), vector(QQ, [0, 0, 1]))
for j in (-1, 0, 1):
    LINES[f"col{j}"] = ([(i, j) for i in (-1, 0, 1)], vector(QQ, [1, 0, j]), vector(QQ, [0, 1, 0]))
LINES["diag+"] = ([(k, k) for k in (-1, 0, 1)], vector(QQ, [1, 0, 0]), vector(QQ, [0, 1, 1]))
LINES["diag-"] = ([(k, -k) for k in (-1, 0, 1)], vector(QQ, [1, 0, 0]), vector(QQ, [0, 1, -1]))
complete = [n for n, (cs, _, _) in LINES.items() if all(c in KEPT for c in cs)]
# symmetries of the board on cells and their stabiliser of A
def syms():
    out = []
    for sw in (False, True):
        for si, sj in product((1, -1), repeat=2):
            out.append(lambda c, sw=sw, si=si, sj=sj: (sj*c[1], si*c[0]) if sw else (si*c[0], sj*c[1]))
    return out
stab = [g for g in syms() if sorted(g(c) for c in KEPT) == sorted(KEPT)]
def line_of(cells):
    for n, (cs, _, _) in LINES.items():
        if sorted(cs) == sorted(cells):
            return n
pairs, seen = [], set()
for L1, L2 in combinations(complete, 2):
    if set(LINES[L1][0]) & set(LINES[L2][0]) == set():
        continue                                   # parallel: done in classify_translates.sage
    key = frozenset([L1, L2])
    if key in seen:
        continue
    for g in stab:
        seen.add(frozenset([line_of([g(c) for c in LINES[L1][0]]), line_of([g(c) for c in LINES[L2][0]])]))
    pairs.append((L1, L2))
print(config, "kept", KEPT, "| complete lines", complete, "| intersecting pairs up to stabiliser", pairs, flush=True)

K0.<I> = QuadraticField(-1)
NORMMAX = 8
G = [a + b*I for a in range(-3, 4) for b in range(-3, 4) if a*a + b*b <= NORMMAX]
dset, dirs = set(), []
for al, be in product(G, G):
    if (al == 0 and be == 0) or al.norm() + be.norm() > NORMMAX or K0.ideal(al, be) != K0.ideal(1):
        continue
    key = "inf" if be == 0 else str(al/be)
    if key not in dset:
        dset.add(key); dirs.append((al, be))

R2.<X1, X2> = QQ[]
def setup(L1, L2):
    cs1, M1, d1 = LINES[L1]; cs2, M2, d2 = LINES[L2]
    v1 = vector(R2, list(M1 - X1*d1)); v2 = vector(R2, list(M2 - X2*d2))
    P = v1.cross_product(v2)
    c0 = (set(cs1) & set(cs2)).pop()
    j1 = cs1.index(c0) - 1; j2 = cs2.index(c0) - 1
    f0 = vec(c0) * P
    assert f0 != 0 and (f0 / ((X1 + j1)*(X2 + j2))) in QQ, (L1, L2, f0)
    rem = [c for c in KEPT if c not in cs1 and c not in cs2]
    forms = {c: R2(vec(c) * P) for c in rem}
    return P, forms

def coeffs(l):
    return tuple(QQ(t) for t in (l.coefficient({X1: 1, X2: 1}), l.coefficient({X1: 1, X2: 0}),
                                  l.coefficient({X1: 0, X2: 1}), l.constant_coefficient()))

def nodes_of(l):
    a, b, c, d = coeffs(l)
    out = []
    vals = [0, 1, -1, None]
    for e1, e2 in product(vals, repeat=2):
        if e1 is None and e2 is None:
            ok = (a == 0)
        elif e1 is None:
            ok = (a*e2 + b == 0)
        elif e2 is None:
            ok = (a*e1 + c == 0)
        else:
            ok = (a*e1*e2 + b*e1 + c*e2 + d == 0)
        if ok:
            out.append((e1, e2))
    return out

def pt(La, x):
    """Points of E over extensions of La with abscissa x (None = O)."""
    if x is None:
        return [(La, None, None)]
    S.<z> = La[]
    res = []
    for fq, _ in (z^2 - (x^3 - x)).factor():
        if fq.degree() == 1:
            res.append((La, x, -fq[0]/fq[1], None))
        else:
            Lr = La.extension(fq, 'v'); Lb = Lr.absolute_field('a'); _, to = Lb.structure()
            res.append((Lb, to(Lr(x)), to(Lr.gen()), to))
    return res

def absol(K, f, name):
    if f.degree() == 1:
        return K, (lambda t: t), -f[0]/f[1]
    Lr = K.extension(f, name); Lb = Lr.absolute_field('a'); _, to = Lb.structure()
    return Lb, (lambda t, to=to, Lr=Lr: to(Lr(t))), to(Lr.gen())

def candidates(l, al, be):
    a, b, c, d = coeffs(l)
    out = []
    # nodes (2-torsion / origin points on Z)
    for e1, e2 in nodes_of(l):
        A0 = None if e1 is None else (K0(e1), K0(0))
        B0 = None if e2 is None else (K0(e2), K0(0))
        out.append((K0, I, A0, B0))
    # points of Z over x = oo (only when the XY coefficient is non-zero)
    R.<x> = K0[]
    if a != 0:
        for side in (0, 1):
            xv = -c/a if side == 0 else -b/a
            for fq, _ in (x^2 - (xv^3 - xv)).factor():
                La, tr, yv = absol(K0, fq, 'w')
                P0 = (La(xv), yv)
                out.append((La, tr(I), P0, None) if side == 0 else (La, tr(I), None, P0))
    if be == 0 or al == 0:
        for e in (0, 1, -1):
            # moving coordinate 2-torsion, the other from l = 0
            if be == 0:
                den = a*e + c
                if den == 0: continue
                xo = -(b*e + d)/den
            else:
                den = a*e + b
                if den == 0: continue
                xo = -(c*e + d)/den
            for fq, _ in (x^2 - (xo^3 - xo)).factor():
                La, tr, yv = absol(K0, fq, 'w')
                if be == 0:
                    out.append((La, tr(I), (La(e), La(0)), (La(xo), yv)))
                else:
                    out.append((La, tr(I), (La(xo), yv), (La(e), La(0))))
        return out
    xb = -(b*x + d)/(a*x + c)
    expr = ((a*xb + b)^2*al^2*(x^3 - x) - (a*x + c)^2*be^2*(xb^3 - xb))
    poly = R(expr.numerator())
    if poly == 0:
        print("    tangency equation vanishes identically: nodes and points at infinity only", flush=True)
        return out
    for fac, _ in poly.factor():
        L1f, tr1, xa = absol(K0, fac, 'u')
        if xa^3 - xa == 0 or (a*xa + c) == 0:
            continue
        S.<z> = L1f[]
        for fq, _ in (z^2 - (xa^3 - xa)).factor():
            La, tr2, ya = absol(L1f, fq, 'v')
            Ia = tr2(tr1(I)); xa2 = tr2(xa)
            ale = al[0] + al[1]*Ia; bee = be[0] + be[1]*Ia
            xbv = -(b*xa2 + d)/(a*xa2 + c)
            yb = -(a*xbv + b)*ale*ya/((a*xa2 + c)*bee)
            assert yb^2 == xbv^3 - xbv
            out.append((La, Ia, (xa2, ya), (xbv, yb)))
    return out

def function_field(La):
    F.<X> = FunctionField(La)
    R.<Yv> = F[]
    M.<Y> = F.extension(Yv^2 - X^3 + X)
    return F, M, EllipticCurve(M, [-1, 0]), X, Y

def marks_on_T(La, Ia, A0, B0, al, be):
    F, M, EM, X, Y = function_field(La)
    def gm(coeffs_, P):
        a_, b_ = ZZ(coeffs_[0]), ZZ(coeffs_[1])
        return a_*P + b_*EM(-P[0], M(Ia)*P[1])
    Q = EM(X, Y)
    PA = EM(0) if A0 is None else EM(M(A0[0]), M(A0[1]))
    PB = EM(0) if B0 is None else EM(M(B0[0]), M(B0[1]))
    return M, PA + gm(al, Q), PB + gm(be, Q)

def odd_mod(La, Ia, A0, B0, al, be, forms, nprimes=3):
    f = La.defining_polynomial(); tested = 0
    for q in primes(1000, 300000):
        if q % 4 != 1 or not f.change_ring(GF(q)).roots():
            continue
        Ps = [P for P in La.primes_above(q) if P.residue_class_degree() == 1]
        if not Ps: continue
        kr = La.residue_field(Ps[0])
        try:
            vals = [kr(Ia)] + ([] if A0 is None else [kr(A0[0]), kr(A0[1])]) + ([] if B0 is None else [kr(B0[0]), kr(B0[1])])
        except (ZeroDivisionError, ValueError, TypeError, ArithmeticError):
            continue
        Fq = GF(q); vals = [Fq(ZZ(v)) for v in vals]
        F, M, EM, X, Y = function_field(Fq)
        def gm(coeffs_, P):
            a_, b_ = ZZ(coeffs_[0]), ZZ(coeffs_[1])
            return a_*P + b_*EM(-P[0], M(vals[0])*P[1])
        try:
            PA = EM(0) if A0 is None else EM(M(vals[1]), M(vals[2]))
            k = 1 if A0 is None else 3
            PB = EM(0) if B0 is None else EM(M(vals[k]), M(vals[k+1]))
        except (TypeError, ValueError):
            continue
        Q = EM(X, Y); A = PA + gm(al, Q); B = PB + gm(be, Q)
        if A.is_zero() or B.is_zero():
            return None
        for c, l in forms.items():
            g = l(A[0], B[0]) if True else None
            if g != 0 and any(e % 2 for p, e in g.divisor().list()):
                return True
        tested += 1
        if tested >= nprimes:
            return False
    return False

def all_even_exact(La, Ia, A0, B0, al, be, forms):
    M, A, B = marks_on_T(La, Ia, A0, B0, al, be)
    if A.is_zero() or B.is_zero():
        return None
    for c, l in forms.items():
        g = l(A[0], B[0])
        if g == 0:
            return "cell vanishes on T"
        if any(e % 2 for p, e in g.divisor().list()):
            return False
    return True

def implicit(La, Ia, A0, B0, al, be, P, dmax=6):
    M, A, B = marks_on_T(La, Ia, A0, B0, al, be)
    coords = [P[k](A[0], B[0]) for k in range(3)]
    F = M.base_field()
    for d in range(1, dmax + 1):
        mons = [e for e in IntegerVectors(d, 3)]
        vals = [prod(coords[k]^e[k] for k in range(3)) for e in mons]
        comps = [[F(c) for c in v.list()] for v in vals]
        den = lcm([c.denominator() for cc in comps for c in cc])
        polys = [[(c*den).numerator() for c in cc] for cc in comps]
        L0 = max(p.degree() for pp in polys for p in pp) + 1
        rows = [vector(La, [pp[0][k] if k <= pp[0].degree() else 0 for k in range(L0)] +
                           [pp[1][k] if k <= pp[1].degree() else 0 for k in range(L0)]) for pp in polys]
        Kr = matrix(La, rows).left_kernel()
        if Kr.dimension() > 0:
            v = Kr.basis()[0]
            return {tuple(mons[k]): v[k] for k in range(len(mons)) if v[k] != 0}
    return None

Rq.<m, S, D> = QQ[]
CELLF = [m + i*S + j*D for i, j in CELLS]
COINC = [S, D, S - D, S + D, S - 2*D, S + 2*D, 2*S - D, 2*S + D]
for L1, L2 in pairs:
    P, forms = setup(L1, L2)
    print(f"\n== pair {L1} & {L2}: remaining cells {list(forms)}; forms {[str(l) for l in forms.values()]}", flush=True)
    gen = [l for l in forms.values() if coeffs(l)[0]*coeffs(l)[3] != coeffs(l)[1]*coeffs(l)[2]]
    if not gen:
        print("   every remaining form factorises: handled by the coordinate-direction candidates only", flush=True)
        gen = list(forms.values())
    lgen = gen[0]
    found = []
    for al, be in dirs:
        for La, Ia, A0, B0 in candidates(lgen, al, be):
            cert = odd_mod(La, Ia, A0, B0, al, be, forms)
            if cert is None:
                continue
            if cert:
                continue
            ev = all_even_exact(La, Ia, A0, B0, al, be, forms)
            if ev is True:
                found.append((La, Ia, A0, B0, al, be))
                print(f"   all even: dir ({al}, {be}) A={A0} B={B0}", flush=True)
            elif ev == "cell vanishes on T":
                print(f"   degenerate: a remaining cell vanishes on dir ({al}, {be}) A={A0} B={B0}", flush=True)
    print(f"   RESULT {L1} & {L2}: {len(found)} translates with all remaining cells even", flush=True)
    for La, Ia, A0, B0, al, be in found:
        f = implicit(La, Ia, A0, B0, al, be, P)
        tag = "[through (O,O): relation curve]" if (A0 is None and B0 is None) else "[classes constant]"
        if f is None:
            print(f"     dir ({al}, {be}) {tag}: no plane relation of degree <= 6", flush=True); continue
        c0 = list(f.values())[0]
        if not all((cc/c0) in QQ for cc in f.values()):
            print(f"     dir ({al}, {be}) {tag}: plane curve not defined over Q", flush=True); continue
        Fh = sum(QQ(cc/c0) * m^e[0] * S^e[1] * D^e[2] for e, cc in f.items())
        Fh = Rq(Fh * lcm([QQ(t).denominator() for t in Fh.coefficients()]))
        Fh = Fh // gcd(Fh.coefficients())
        degen = Fh.degree() == 1 and any(Fh.divides(t) for t in CELLF + COINC)
        F100 = Fh(1, 0, 0)
        print(f"     dir ({al}, {be}) A={A0} B={B0} {tag}: {Fh} = 0{'  DEGENERATE' if degen else ''};"
              f" F(1,0,0) = {F100} ({'fails the 2-adic filter' if F100 % 8 else 'needs the full ball test'})", flush=True)
