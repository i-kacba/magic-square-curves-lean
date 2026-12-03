\\ Consistency check of the K3 model of the chi_S piece of 8c (NINE.md, section N4):
\\   K3_S: y^2 = u v (u - v)(u - z) Q,  Q = (u - v - z)^2 - 4 v z.
\\ Its anti-invariant cohomology is V_{chi_S} (dimension 3) plus the class E+ - E- of the A3 point
\\ (0:1:1) where Q is tangent to u = 0; Frobenius acts on that class by the character of the local
\\ square root, (v z (u-v)(u-z))(0,1,1) = 1 * 1 * (-1) * (-1) = 1 up to the tangency constant.
\\ We print S(p) = sum_{P in P^2(F_p)} chi(f(P)) and compare it with tr(V_S) from octic_twisted.json:
\\ S(p) = tr(V_S) + eps(p) * (p + 1) - eps(p) (the A3 class contributes eps(p)*p to H^2 and the plane
\\ sum misses the whole exceptional curve over the point except ...), see NINE.md for the comparison.
fS(u, v, z) = u*v*(u-v)*(u-z)*((u-v-z)^2 - 4*v*z);
S(p) = {
  my(s = 0);
  for (a = 0, p-1, for (b = 0, p-1, s += kronecker(fS(1, a, b), p)));
  for (b = 0, p-1, s += kronecker(fS(0, 1, b), p));
  s += kronecker(fS(0, 0, 1), p);
  s;
}
forprime (p = 5, 43, print(p, " ", S(p)));
quit;
