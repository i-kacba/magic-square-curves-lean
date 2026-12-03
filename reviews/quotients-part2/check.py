"""Exact audits for the seven-line quotient, its case-1 fibration and the 7g quartic."""

import json
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path

import sympy as sp
from cypari2 import Pari

PARI = Pari()
P_BREMNER = (180625, -41496, 138600)
A = tuple((i, j) for i, j in product(range(-1, 2), repeat=2)
          if (i, j) not in ((-1, 0), (-1, 1)))


def square(value):
    a, b = map(int, sp.Rational(value).as_numer_denom())
    return a >= 0 and isqrt(a)**2 == a and isqrt(b)**2 == b


def zero(value):
    assert sp.cancel(value) == 0, sp.factor(value)


def pari_curve(a2, a4):
    return PARI.ellinit([0, str(a2), 0, str(a4), 0])


def rank(curve):
    return list(map(int, PARI.ellrank(curve)[:2]))


def quotient_models():
    def line(cell):
        return sp.Matrix((1, *cell))

    def name(cell):
        i, j = cell
        return "m"+("+S" if i == 1 else "-S" if i == -1 else "")+("+D" if j == 1 else "-D" if j == -1 else "")

    intersections = {}
    for c, d in combinations(A, 2):
        pt = tuple(map(int, line(c).cross(line(d))))
        divisor = gcd(*pt)
        if next(v for v in pt if v) < 0:
            divisor = -divisor
        intersections.setdefault(tuple(v//divisor for v in pt), set()).update((c, d))
    triples = [cells for cells in intersections.values() if len(cells) == 3]
    allowed = []
    for left, right in combinations(triples, 2):
        if left & right:
            allowed.append({frozenset(left), frozenset(right)})
    assert len(allowed) == 5

    root = Path(__file__).resolve().parents[2]
    models = json.loads((root/"surfaces/quotients/sevenline_models.json").read_text())
    u, v, p = sp.symbols("u v p")
    fibres = []
    for row in models:
        cells = {name(c): c for c in A}
        a = [cells[c] for c in row["a"]]
        b = [cells[c] for c in row["b"]]
        c = [cells[c] for c in row["c"]]
        middle = cells[row["M"]]
        left, right = set(a+[middle]), set(b+[middle])
        allowed.remove({frozenset(left), frozenset(right)})
        subspace = {frozenset(s) for j in (0, 2, 4, 6) for s in combinations(A, j)
                    if len(left & set(s)) % 2 == len(right & set(s)) % 2 == 0}
        assert len(subspace) == 16 and set.union(*(set(s) for s in subspace)) == set(A)
        for crossing in intersections.values():
            restrictions = {s & crossing for s in subspace}
            size = 4 if crossing in (left, right) else 2**len(crossing)
            assert len(restrictions) == size
        span = {frozenset()}
        for character in row["W"]:
            vector = frozenset(cells[i] for i in character)
            span |= {s ^ vector for s in span}
        assert span == subspace
        pt = (line(a[0])+u*line(a[1])).cross(line(b[0])+v*line(b[1]))
        forms = {name(cell): sp.expand(line(cell).dot(pt)) for cell in A}
        for k, equation in row["cells"].items():
            zero(forms[k]-sp.sympify(equation))
        for character, equation in zip(row["W"], row["fT"]):
            zero(sp.prod(forms[k] for k in character)-sp.sympify(equation))
        zero(forms[row["M"]]/forms[row["a"][0]]-sp.sympify(row["g1"]))
        zero(forms[row["M"]]/forms[row["b"][0]]-sp.sympify(row["g2"]))
        u0, v0 = map(sp.Rational, row["bremner"])
        point = sp.Matrix(P_BREMNER)
        assert u0 == -line(a[0]).dot(point)/line(a[1]).dot(point)
        assert v0 == -line(b[0]).dot(point)/line(b[1]).dot(point)
        assert square(-u0)
        cubic = sp.Poly(sp.prod(forms[name(cell)] for cell in b+c).subs(u,-p*p), v)
        assert cubic.degree() == 3 and cubic.nth(0) == 0
        coeff = [cubic.nth(j) for j in range(1,4)]
        a2, a4 = coeff[1], sp.expand(coeff[0]*coeff[2])
        delta = sp.Poly(16*a4*a4*(a2*a2-4*a4), p)
        c4 = sp.Poly(16*(a2*a2-3*a4), p)
        c6 = sp.Poly(-64*a2**3+288*a2*a4, p)
        counts = Counter()

        def valuation(poly,f):
            return next((e for h,e in poly.factor_list()[1] if h == f), 0)

        def add_fibre(v4, v6, vd, degree):
            scale = min(v4//4,v6//6,vd//12)
            vd -= 12*scale
            if vd:
                assert v4-4*scale == 0
                counts[vd] += degree

        for f, m in delta.factor_list()[1]:
            add_fibre(valuation(c4,f), valuation(c6,f), m, f.degree())
        add_fibre(16-c4.degree(),24-c6.degree(),48-delta.degree(),1)
        assert counts == ({2: 4, 4: 4} if row["case"] in (1,3,4) else {2: 8, 4: 2})
        p0 = sp.sqrt(-u0)
        x0 = v0*coeff[2].subs(p,p0)
        a2, a4 = a2.subs(p,p0), a4.subs(p,p0)
        y2 = x0*(x0*x0+a2*x0+a4)
        assert square(y2)
        fibres.append((row["case"], counts, a2, a4, x0, sp.sqrt(y2)))
    assert not allowed
    return fibres


def normal_form():
    P, Q, a, b = sp.symbols("P Q a b")
    m = 1+P*(Q-1)
    S, D = (1-P)*(2*Q-1), (1-Q)*(2-P)
    values = (P*(2*Q-1), 2*Q-1, m, 2*(P-1)*(Q-1)+1, (2-P)*(2*Q-1), Q*(2-P), 2-P)
    for (i,j), value in zip(A, values):
        zero(m+i*S+j*D-value)
    p = (a*a-2*a-1)/(a*a+1)
    s = (a*a+2*a-1)/(a*a+1)
    q = (b*b-2*b+2)/(b*b-2)
    t = (b*b-4*b+2)/(b*b-2)
    zero(p*p+s*s-2)
    zero((s-p)/(2-p-s)-a)
    zero(2*q*q-t*t-1)
    zero(2*(q-t)/(2*q-t-1)-b)
    point = {P:sp.Rational(289,205)**2, Q:sp.Rational(373,527)**2}
    coords = tuple(e.subs(point) for e in (m,S,D))
    assert coords == tuple(sp.Rational(z*23**2, 205**2*527**2) for z in P_BREMNER)
    vals = (P,Q,2-P,2*Q-1,m,m+D)
    expected = (sp.Rational(289,205),sp.Rational(373,527),sp.Rational(23,205),
                sp.Rational(23,527),sp.Rational(115,1271),sp.Rational(2599,21607))
    assert tuple(z.subs(point) for z in vals) == tuple(z*z for z in expected)
    print("Normal form and board:", coords)


def specialize():
    p = sp.symbols("p")
    r,s = 2*(p*p-1)**2, p*p*(2*p*p-3)
    a2, a4 = -(r+s), r*s
    for f, g in ((r,s),(r,r-s),(s,s-r)):
        coeff, irreducibles = sp.factor_list(f*g)
        factors = [h for h,_ in irreducibles]
        content = list(sp.factorint(abs(int(coeff))))
        for n in range(1,len(factors)+1):
            for h in combinations(factors,n):
                val = sp.prod(h).subs(p,11)
                for flags in product((0,1), repeat=len(content)):
                    ratio = val*sp.prod(k**e for k,e in zip(content,flags))
                    assert not square(ratio) and not square(-ratio)
    E11 = pari_curve(a2.subs(p,11), a4.subs(p,11))
    assert rank(E11) == [1,1]
    assert int(PARI.elltors(E11)[0]) == 4
    print("p=11: specialization criterion, rank 1, torsion order 4")
    return p,a2,a4,r,s


def section_counts(p,a2,a4,r,s):
    def add(P,Q):
        x,y = P
        u,v = Q
        if x == u:
            lam = (3*x*x+2*a2*x+a4)/(2*y)
        else:
            lam = (v-y)/(u-x)
        xx = sp.cancel(lam*lam-a2-x-u)
        return xx, sp.cancel(lam*(x-xx)-y)

    R = (2*p**2*(p**2-1),)*2
    Z0 = (p**2*(p**2-1),p**2*(p**2-1)*(2-p**2))
    assert add(R,Z0) == (sp.expand(r),0)
    G = add(R,R)
    for expected in (2,6,14):
        T = sp.cancel(R[0]/(2*p**2*(p**2-1)))
        assert square(T.as_leading_term(p).as_coeff_exponent(p)[0])
        N,D = sp.fraction(sp.cancel(2*T-1))
        support = {sp.Poly(p*p-2,p).monic()}
        for H in (N,D):
            support.update(sp.Poly(f,p).monic() for f,e in sp.factor_list(H)[1] if e%2)
        count = sum(f.degree() for f in support)+(sp.degree(N,p)-sp.degree(D,p))%2
        assert count == expected
        print("Section branch total:", count)
        if expected != 14:
            R = add(R,G)


def reduction_certificate(p,a2,a4):
    def reduce(n, l):
        a,b = map(int, sp.Rational(n).as_numer_denom())
        return a*pow(b,-1,l) % l

    p0 = sp.Rational(289,205)
    b2,b4 = a2.subs(p,p0),a4.subs(p,p0)
    R1 = 2*p0*p0*(p0*p0-1)
    R0 = R1*sp.Rational(373,527)**2
    y = sp.sqrt(R0*(R0*R0+b2*R0+b4))
    assert y.is_Rational
    E = pari_curve(b2,b4)
    assert rank(E) == [2,2]
    assert int(PARI.elltors(E)[0]) == 4
    for ell in (3,5,7):
        relations = set(product(range(ell), repeat=2))-{(0,0)}
        cert = []
        for l in map(int,sp.primerange(5,1600)):
            try:
                c2,c4,x0,x1,y0 = (reduce(x,l) for x in (b2,b4,R0,R1,y))
            except ValueError:
                continue
            if c4*(c2*c2-4*c4)%l == 0:
                continue
            e = PARI.ellinit([0,c2,0,c4,0],PARI.Mod(1,l))
            order = int(PARI.ellcard(e))
            if order%ell != 0:
                continue
            U,V = (PARI.ellmul(e,P,order//ell) for P in ([x0,y0],[x1,x1]))
            new = {(a,b) for a,b in relations
                   if PARI.elladd(e,PARI.ellmul(e,U,a),PARI.ellmul(e,V,b)) == [0]}
            if new != relations:
                cert.append((l,order,str(U),str(V)))
            relations = new
            if not relations:
                print("Independent Bremner and R1:", ell, cert)
                return
    raise AssertionError("no reduction certificate")


def quartics():
    x,z = sp.symbols("x z")
    f = x**3-x
    equation = (x+2)**2*z*z+2*(x-2)*(2*x+1)*z+(2*x-1)**2
    zero(sp.discriminant(equation,z)+96*f)
    w = ((x+2)**2*z+(x-2)*(2*x+1))/12
    assert sp.rem(sp.expand(144*w*w+24*f), equation, z) == 0
    lhs = (x+2)**2*f*(x+z-2)/2-18*w*w*(w-1)**2
    assert sp.rem(sp.expand(lhs),equation,z) == 0
    # Independent parity computation for the previously corrected 7d quartic.
    z = -(x*x+1)**2/(4*f)
    support = set()
    for g in (x-1,x,x+1,z-1,z,z+1,2*x-z):
        n,d = sp.fraction(sp.cancel(g/(x-1)))
        assert (sp.degree(n,x)-sp.degree(d,x))%2 == 0
        support.update(sp.Poly(h,x).monic().as_expr()
                       for poly in (n,d) for h,e in sp.factor_list(poly)[1] if e%2)
    assert support == {x-1,x,x+1}
    print("7g discriminant and class-2 identity, 7d quartic branch set:", support)


def main():
    normal_form()
    params = specialize()
    section_counts(*params)
    reduction_certificate(*params[:3])
    quartics()
    for case, fibres, a2,a4,x,y in quotient_models():
        E = pari_curve(a2,a4)
        r = 4 if case in (2,5) else 2
        assert rank(E) == [r,r]
        P = list(map(str,(x,y)))
        torsion = int(PARI.elltors(E)[0])
        assert PARI.ellmul(E,P,torsion) != [0]
        print("Case", case, sorted(fibres.items()), "rank", r, "torsion", torsion)


if __name__ == "__main__":
    main()
