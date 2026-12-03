# Explicit (2,2)-splitting E1 x E2 -> J(C) -> Sym^2 P^1 for C: y^2 = z^6 - 1 and the parity of the
# centre cell along it (exotic track).
# Run: nice -n 19 timeout 1800 sage exotic/scripts/product_check.sage
#
# z-coordinate (over Q(sqrt-3)): the Moebius map z = (x - zeta6)/(x - zeta6bar) sends the six Weierstrass
# parameters {oo,2,-1,0,1,1/2} of the hourglass six-set to the sixth roots of unity, the involution mu to
# z -> -z, and the centre line to z1 + z2 = 0.
# E1 = C/<(z,y)->(-z,y)>:  v^2 = u^3 - 1,  u = z^2, v = y
# E2 = C/<(z,y)->(-z,-y)>: v^2 = u(u^3 - 1), u = z^2, v = y z

A.<u1, v1, u2, v2, z> = QQ[]
I1 = v1^2 - (u1^3 - 1)
I2 = v2^2 - u2*(u2^3 - 1)
# cubic c(z) = c0 + c1 z + c2 z^2 + c3 z^3 through (+-s, v1) and (t, v2/t), (-t, -v2/t), s^2=u1, t^2=u2
F = Frac(A)
c3 = v2/(u2*(u2 - u1)); c1 = -u1*c3
c2 = v1/(u1 - u2);      c0 = -c2*u2
cz = c0 + c1*z + c2*z^2 + c3*z^3
N = z^6 - 1 - cz^2
lead = 1 - c3^2
tau1 = 2*c2*c3/lead
# tau2 from the even part: lead*(w-u1)(w-u2)(w+tau2) = w^3 - 1 - E(w)^2 - w O(w)^2 ; constant term:
tau2 = -(1 + c0^2)/(lead*u1*u2)
# check: N == lead*(z^2-u1)*(z^2-u2)*(z^2 - tau1*z + tau2) modulo the curve equations
diff = N - lead*(z^2 - u1)*(z^2 - u2)*(z^2 - tau1*z + tau2)
num = diff.numerator()
Iq = A.ideal([I1, I2])
print("reduction identity holds modulo the curve equations:", num in Iq)

# the six cells (z1 - zeta)(z2 - zeta) = zeta^2 - tau1 zeta + tau2 (tau0 = 1) and the centre tau1
K.<e> = CyclotomicField(6)
roots6 = [e^k for k in range(6)]
print("sixth roots:", roots6)

# restrict to slices: fix e2 = (u2, v2) a point over a number field; get a function on E1 over that field;
# compute the divisor of  Phi = tau1 / (cell at zeta=1)  and report its odd part.
def slice_odd_support(u2val, field):
    Rv.<V> = field[]
    v2sq = field(u2val*(u2val^3 - 1))
    # adjoin sqrt(v2sq) if needed, as an absolute number field
    if not v2sq.is_square():
        Lrel.<r> = field.extension(V^2 - v2sq)
        Lf.<a> = Lrel.absolute_field()
        from_abs, to_abs = Lf.structure()
        v2val = to_abs(r); u2v = to_abs(Lrel(u2val))
    else:
        Lf = field; v2val = v2sq.sqrt(); u2v = field(u2val)
    FF.<U> = FunctionField(Lf)
    Ry.<Y> = FF[]
    EF.<W> = FF.extension(Y^2 - (U^3 - 1))
    subs = {u1: U, v1: W, u2: u2v, v2: v2val}
    def ev(expr):
        n = expr.numerator(); d = expr.denominator()
        return EF(n.subs(subs)) / EF(d.subs(subs))
    t1 = ev(F(tau1)); t2 = ev(F(tau2))
    one = Lf(1)
    cell1 = one - t1 + t2
    Phi = t1/cell1
    Dv = Phi.divisor()
    odd = [(pl, mult) for pl, mult in Dv.list() if mult % 2 != 0]
    return Lf, odd

for u2val in [2, 3, -1/2]:
    Lf, odd = slice_odd_support(QQ(u2val), K)
    print("slice u2 =", u2val, " field degree", Lf.degree(), " odd places of Phi on E1:")
    for pl, mult in odd:
        print("    ", pl, " multiplicity", mult)
