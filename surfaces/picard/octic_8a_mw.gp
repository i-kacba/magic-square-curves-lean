\\ T(8a): the sigma-odd piece of the eight-line double plane 8a is (birationally) the elliptic
\\ surface E: d V^2 = (W-a)(W-b)(W-c), d = l(l+1), a = (l^2-1)^2, b = l^2(l+1)^2, c = l^2(l-1)^2
\\ (NINE.md, Proposition N5).  We prove rank E^{(-6)}(Q(l)) = 0, where E^{(-6)} is the twist by
\\ -6 (d = -6 l (l+1)), by specialisation at l0 with rank E^{(-6)}_{l0}(Q) = 0 (ellrank) and the
\\ injectivity criterion of Gusic-Tadic (J. Number Theory 148 (2015), Theorem 1.1):
\\ for E: y^2 = (x-e1)(x-e2)(x-e3), e_j in Z[t], specialisation at t0 is injective if for every
\\ nonconstant square-free divisor h in Z[t] of (e1-e2)(e1-e3), (e2-e1)(e2-e3) or (e3-e1)(e3-e2),
\\ h(t0) is not a square in Q.
\\ Run:  gp -q octic_8a_mw.gp
default(parisizemax, "1G");
twistcurve(l0, s) = {my(d = s*l0*(l0+1), a=(l0^2-1)^2, b=l0^2*(l0+1)^2, c=l0^2*(l0-1)^2);
  ellinit([0, -(d*a+d*b+d*c), 0, d^2*(a*b+a*c+b*c), -d^3*a*b*c]);}
\\ e_j(t) for the twist by s: e = s*t*(t+1)*{a,b,c}
E3(s) = {my(t='t, d = s*t*(t+1)); [d*(t^2-1)^2, d*t^2*(t+1)^2, d*t^2*(t-1)^2];}
\\ condition (A) at t0 (rational): all nonconstant squarefree divisors
condA(s, t0) = {
  my(e = E3(s), prods = [(e[1]-e[2])*(e[1]-e[3]), (e[2]-e[1])*(e[2]-e[3]), (e[3]-e[1])*(e[3]-e[2])]);
  for (k = 1, 3,
    my(F = factor(prods[k]), irr = [], ct = content(prods[k]));
    \\ irreducible factors: -1, the primes of the content, and the nonconstant factors
    my(cons = concat([-1], factor(abs(ct))[,1]~), pols = []);
    for (i = 1, #F~, if (poldegree(F[i,1]) > 0, pols = concat(pols, [F[i,1]/content(F[i,1])])));
    for (m = 1, 2^#pols - 1,
      my(hv = 1);
      for (i = 1, #pols, if (bittest(m, i-1), hv *= subst(pols[i], 't, t0)));
      for (n = 0, 2^#cons - 1,
        my(v = hv);
        for (j = 1, #cons, if (bittest(n, j-1), v *= cons[j]));
        if (v != 0 && issquare(v), return(0)))));
  1;
}
{
  my(found = 0);
  forstep (den = 1, 12, 1, for (num = -40, 40,
    my(t0 = num/den);
    if (denominator(t0) != den || t0 == 0 || t0 == 1 || t0 == -1 || t0 == 1/2 || t0 == -1/2, next);
    if (!condA(-6, t0), next);
    my(E = twistcurve(t0, -6), r = ellrank(E));
    print("t0 = ", t0, ": condition (A) holds; rank bounds of E^(-6)_t0 over Q: ", r[1..2]);
    if (r[2] == 0, found++; if (found >= 3, break(2)))));
}
quit;
