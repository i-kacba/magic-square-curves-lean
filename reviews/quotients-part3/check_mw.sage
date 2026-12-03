"""Mordell–Weil, specialization, independence, and branch checks for the five pencils."""
from itertools import combinations
from pathlib import Path
import re
import sys

R.<w> = QQ[]
F = R.fraction_field()
C.<z,T> = QQ[]
PBR = vector(QQ, (180625,-41496,138600))
GRID = {(i,j) for i in (-1,0,1) for j in (-1,0,1)} - {(-1,0),(-1,1)}
CASES = (
    (((-1,-1),(0,-1)),((1,0),(1,1)),(1,-1),-10/3,-10/3,19),
    (((-1,-1),(1,1)),((0,-1),(0,1)),(0,0),-14,-10/3,18),
    (((-1,-1),(1,-1)),((0,0),(0,1)),(0,-1),-10/3,-10/3,19),
    (((0,-1),(1,-1)),((0,0),(1,1)),(-1,-1),-10/3,-10/3,20),
    (((-1,-1),(0,0)),((1,-1),(1,0)),(1,1),-17/3,-15/2,18),
)


def line(c):
    return vector(QQ,(1,*c))


def Eof(U,V,K):
    return EllipticCurve(K,[0,U+V,0,U*V,0])


def rat(f,a):
    return f.numerator()(a)/f.denominator()(a)


def model(case):
    ac,bc,mc,wcert,wsat,rho = CASES[case-1]
    others = sorted(GRID-set(ac+bc+(mc,)))
    a,b = list(map(line,ac)),list(map(line,bc))
    M = line(mc)
    pt = (a[0]-z*z*a[1]).cross_product(b[0]-T*b[1])
    rad = list(C(f) for f in (
        z^2*T-z^2+1, 2*z^2*T-2*z^2-2*T+3,
        2*(z^2*T-z^2+2*T), z^2*T-z^2+3*T+1,
        -2*(z^2*T-z^2-3*T+1), -(z^2*T-z^2-T),
        2*z^2*T+z^2-2*T, z^2+T-1,
        -(z^2*T-z^2-T), z^2*T-z^2-3*T+4,
    ))[2*case-2:2*case]
    for r,c in zip(rad,others):
        trial = C(pt.dot_product(line(c))*pt.dot_product(M)*
                  pt.dot_product(a[1])*pt.dot_product(b[1]))
        for f in (trial,r):
            assert f
        S.<z0,q> = QQ[]
        f = S(trial(z0,q*q))/S(r(z0,q*q))
        assert f.is_square(),(case,c)
    def coeff(f,i):
        return R({k[0]:v for k,v in f.dict().items() if k[1]==i})

    (A1,B1),(A2,B2) = [(coeff(r,1),coeff(r,0)) for r in rad]
    U,V = B1*A2,A1*B2
    wx = (a[0].dot_product(PBR)/a[1].dot_product(PBR)).sqrt()
    Tx = b[0].dot_product(PBR)/b[1].dot_product(PBR)
    ptD = (a[0]-w*w*a[1]).cross_product(vector(QQ,(0,0,1)))
    TD = F(b[0].dot_product(ptD))/F(b[1].dot_product(ptD))
    ga = C.fraction_field()(pt.dot_product(M)/pt.dot_product(a[0]))
    gb = C.fraction_field()(pt.dot_product(M)/pt.dot_product(b[0]))
    assert all(k[1]==0 for f in (ga.numerator(),ga.denominator()) for k in f.dict())
    assert all(k[0]==0 for f in (gb.numerator(),gb.denominator()) for k in f.dict())
    ga = F(coeff(ga.numerator(),0))/coeff(ga.denominator(),0)
    gb = F(R(gb.numerator()(1,w)))/R(gb.denominator()(1,w))
    return U,V,A1*A2,TD,QQ(wx),QQ(Tx),ga,gb,(A1,B1,A2,B2)


def validate_specialization(U,V,w1,delta=R(1)):
    twisted = [R(delta*U), R(delta*V)]
    scale = lcm(c.denominator() for f in twisted for c in f.list())
    u,v = [scale^2*f for f in twisted]
    g = u*v*(u-v)
    qs = []
    unit = QQ(g.leading_coefficient())
    for f,e in g.factor():
        primitive = f*lcm(c.denominator() for c in f.list())
        unit /= primitive.leading_coefficient()^e
        qs.append(QQ(primitive(w1)))
    assert unit.denominator()==1
    assert all(qs)
    vals = [QQ(-1)]+[QQ(p) for p,e in unit.numerator().factor()]+qs
    primes = sorted({p for a in vals for p,e in (a.numerator()*a.denominator()).factor()})
    M = matrix(GF(2),[[a<0]+[a.valuation(p)%2 for p in primes] for a in vals])
    assert M.rank()==len(vals), (w1,delta,vals)
    assert u(w1)*v(w1)*(u(w1)-v(w1))
    return [ZZ(a.numerator()*a.denominator()).squarefree_part() for a in vals]


def special(U,V,a,delta=1):
    return Eof(QQ(U(a))*delta,QQ(V(a))*delta,QQ)


def primitive(E,x):
    P = E.lift_x(QQ(x))
    Em = E.minimal_model()
    P = E.isomorphism_to(Em)(P)
    assert not P.has_finite_order()
    assert Em.saturation([P])[1] == 1
    return tuple(P.xy())


def fibres(U,V):
    discr = U^2*V^2*(U-V)^2
    c4 = U^2-U*V+V^2
    assert discr.gcd(c4).degree()==0
    order = 24-discr.degree()
    if order:
        assert c4.degree()==8
    finite = [e for f,e in discr.factor() for j in range(f.degree())]
    return sorted(finite + ([order] if order else []))


def prove_independent(E,points):
    """Find an exact modular certificate for independence modulo torsion."""
    for ell in (3,5,7,11,13):
        relations = []
        certificate = []
        kill_torsion = None
        for p in prime_range(5,1600):
            if p==ell or E.discriminant().valuation(p)!=0:
                continue
            if any(Fraction.denominator()%p==0 for P in points for Fraction in P.xy()):
                continue
            if any(a.denominator()%p==0 for a in E.a_invariants()):
                continue
            Ebar = E.change_ring(GF(p))
            N = Ebar.cardinality()
            if N%ell:
                kill_torsion = (p,N)
            elif N%(ell^2):
                projected = [N//ell*Ebar(GF(p)(P[0]),GF(p)(P[1])) for P in points]
                base = next((P for P in projected if P),None)
                if base is not None:
                    row = [next(j for j in range(ell) if j*base==P) for P in projected]
                    if matrix(GF(ell),relations+[row]).rank()>len(relations):
                        relations.append(row)
                        certificate.append((p,N,row))
            if kill_torsion and len(relations)==len(points):
                return ell,kill_torsion,certificate
    raise ArithmeticError("No exact reduction certificate found")


def odd(f):
    f = f.monic()
    a = f.gcd(f.derivative())
    b = f//a
    res = f.parent()(1)
    i = 1
    while b.degree()>0:
        c = a.gcd(b)
        if i%2:
            res *= b//c
        a,b = a//c,c
        i += 1
    return res


def branch(*functions):
    P = functions[0].numerator().parent()
    seen = P(1)
    at_inf = False
    for f in functions:
        a,b = f.numerator(),f.denominator()
        seen = seen.lcm(odd(a)*odd(b))
        at_inf |= bool((a.degree()-b.degree())%2)
    return seen.degree()+at_inf


DX = {2: (2*(w^2+1),2*(w^2-1)), 5: (2-w^2,-(w^2-1)*(w^2-2))}
HX = {2: (-2,2*w^2*(w^2+2)),4: (-1,R(-2)),5: (-2,-w^2*(w^2-1))}


def bisection_rank_checks(case,U,V,wx):
    doc = Path(f"surfaces/quotients/sevenline_mw_case{case}.out").read_text()
    records = re.findall(r"^ +delta = (-?\d+) \* (.+?): rank of E\^delta over Q\(w\) <= (\d+) \(w1 = ([^\)]+)\)",doc,re.M)
    # Factor displays omit brackets around the scalar times the polynomial.
    counts = [0,0]
    for c,f,r,a in records:
        a = QQ(a)
        delta = R(c)*R(f.replace("ww","w"))
        assert delta(wx).is_square() and delta(wx)
        validate_specialization(U,V,a,delta)
        r = int(r)
        counts[r] += 1
        if (r==0 and counts[0]<=2) or (case in DX and delta==DX[case][0]):
            lo,hi = pari(special(U,V,a,delta(a)).minimal_model()).ellrank()[:2]
            assert hi==r
            print("  bisection specialization",delta,a,list((lo,hi)),flush=True)
    assert len(records)==sum(counts)
    return counts


def full_case(case,geometry):
    U,V,A,TD,wx,Tx,g1,g2,AB = model(case)
    A1,B1,A2,B2 = AB
    xd = A*TD
    def roots(t, base=w):
        return [t,A1(base)*t+B1(base),A2(base)*t+B2(base)]
    def square_pattern(t, base=w):
        return [f.is_square() for f in roots(t, base)]
    expected = [True,case!=4,case!=4]
    assert square_pattern(TD)==expected
    a,b = CASES[case-1][3:5]
    cert = validate_specialization(U,V,a)
    E1 = special(U,V,a)
    ranks = pari(E1.minimal_model()).ellrank()[:2]
    assert list(ranks)==[1,1] and E1.torsion_order()==4
    validate_specialization(U,V,b)
    sat = primitive(special(U,V,b),rat(xd,b))
    fib = fibres(U,V)
    rho = CASES[case-1][-1]
    E = Eof(F(U),F(V),F)
    assert E.j_invariant().numerator().degree()>0
    print("case",case,"GT reduced square-class columns",cert,
          "rank bounds",list(ranks),"primitive point",sat,
          "fibres",fib,"geometric rank",rho-2-sum(n-1 for n in fib),flush=True)
    E0 = special(U,V,wx)
    P,Q = (E0.lift_x(QQ(t)) for t in (rat(xd,wx),A(wx)*Tx))
    assert P and Q
    print("  exact fibre independence at",wx,prove_independent(E0,[P,Q]),flush=True)
    if case in DX:
        delta,xP = DX[case]
        X = E0.lift_x(xP(wx))
        print("  bisection fibre independence",prove_independent(E0,[P,Q,X]),flush=True)
    if case in HX:
        d,xH = HX[case]
        assert (F(xH*(xH+U)*(xH+V))/d).is_square()
        validate_specialization(U,V,b,d)
        E2 = special(U,V,b,d)
        assert E2.torsion_order()==4
        print("  primitive on twist",d,primitive(E2,d*xH(b)),"torsion",E2.torsion_order(),flush=True)
    counts = bisection_rank_checks(case,U,V,wx)
    print("  screened twists by upper bound",counts,flush=True)
    if not geometry:
        return
    D = E.lift_x(F(xd))
    branch_rational = []
    for j in (1,3,5,7):
        t0 = (j*D)[0]/F(A)
        assert square_pattern(t0)==expected
        branch_rational.append(branch(g1,rat(g2,t0)))
    assert branch_rational == ([2,10,26,50] if case in (2,5) else [2,6,14,26])
    print("  branch counts over Q" if case!=4 else "  cubic image pullbacks over Q",
          branch_rational,flush=True)
    if case in HX:
        d,xH = HX[case]
        K.<sqrt_d> = QuadraticField(d)
        L = K['w'].fraction_field()
        EK = Eof(L(U),L(V),L)
        DK = EK(L(D[0]),L(D[1]))
        H = EK.lift_x(L(xH))
        if case==4:
            X = DK+H+EK(-L(V),0)
            assert square_pattern(X[0]/L(A))==[True,True,True]
            print("  case 4 has an actual section over Q(i)",flush=True)
        labels = []
        for j in (-1,1,3):
            for h in (-4,-2,2,4):
                t0 = (j*DK+h*H)[0]/L(A)
                assert square_pattern(t0)==expected
                if case==4:
                    assert all((f/L(g1)).is_square() for f in roots(t0)[1:])
                labels.append((j,h,branch(L(g1),rat(L(g2),t0))))
        print("  quadratic-field branch counts",labels,flush=True)
    if case in DX:
        delta,xP = DX[case]
        z0 = delta(wx).sqrt()
        v = F(w)
        w1 = wx + (2*z0*v-delta.derivative()(wx))/(delta.leading_coefficient()-v*v)
        z1 = z0+v*(w1-wx)
        assert delta(w1)==z1*z1
        assert rat(g1,w1).is_square()
        EX = Eof(F(U(w1)),F(V(w1)),F)
        RX = EX(rat(F(D[0]),w1),rat(F(D[1]),w1))
        yP = (F(xP*(xP+U)*(xP+V))/delta).sqrt()
        PX = EX(xP(w1), rat(yP,w1)*z1)
        result = set()
        for j in (-3,-1,1,3):
            for n in (-3,-2,-1,1,2,3):
                t0 = (j*RX+2*n*PX)[0]/F(A(w1))
                assert square_pattern(t0,w1)==expected
                result.add(branch(rat(g2,t0)))
        assert result=={16,32,64,80,144,160}, result
        print("  bisection branch counts",sorted(result),flush=True)


if __name__=="__main__":
    modes = sys.argv[1:]
    for case in range(1,6):
        if str(case) in modes or not any(m.isdigit() for m in modes):
            full_case(case,"branches" in modes)
