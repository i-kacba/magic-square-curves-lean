\\ Consistency check of the elliptic model of the sigma-odd piece of 8a (NINE.md, Proposition N5):
\\ the trace of Frobenius on the essential lattice of the elliptic surface
\\   E: d V^2 = (W-a)(W-b)(W-c), d = l(l+1), a = (l^2-1)^2, b = l^2(l+1)^2, c = l^2(l-1)^2,
\\ namely -sum_{l in P^1(F_p)} a_l(E) (bad fibres: I4 at l = 1 and I2 at l = -1/2 contribute
\\ (-2/p), I2 at l = 1/2 contributes (6/p), the additive fibres at l = 0, -1, oo contribute 0),
\\ must equal the trace on the octic piece V^-, (t(id) - t(D->-D))/2 from octic_twisted.json.
\\ Run: gp -q octic_8a_check.gp   (prints p and the essential trace)
ess(p) = {
  my(s = 0);
  for (l0 = 0, p-1,
    my(l = Mod(l0, p));
    if (l == 0 || l == 1 || l == -1 || 2*l == 1 || 2*l == -1, next);
    my(d = l*(l+1), a = (l^2-1)^2, b = l^2*(l+1)^2, c = l^2*(l-1)^2);
    my(E = ellinit([0, -d*(a+b+c), 0, d^2*(a*b+a*c+b*c), -d^3*a*b*c]));
    s += ellap(E));
  s += kronecker(-2, p) + kronecker(6, p) + kronecker(-2, p);
  -s;
}
forprime (p = 5, 43, print(p, " ", ess(p)));
quit;
