\\ Smoke test for command-line gp: ranks, generators, point counts.
\\ Run: gp -q tools/checks/gp_check.gp
E = ellinit([-49, 0]);
print("ellrank [r_min, r_max, ...] = ", ellrank(E));
print("ellanalyticrank = ", ellanalyticrank(E)[1]);
print("saturated generators = ", ellsaturation(E, ellrank(E)[4], 100));
print("#E(F_p) for p = 101, 103, 107: ", vector(3, k, ellcard(E, prime(25 + k))));
\\ Rational points of small height on a genus-2 curve y^2 = x^6 + 1 (hyperelliptic search).
print("hyperellratpoints(x^6+1, 100) = ", hyperellratpoints(x^6 + 1, 100));
\\ Point count of the quartic del Pezzo x1^2+x2^2 = 2x0^2 = x3^2+x4^2 in P^4 over F_7 (brute force).
p = 7; n = 0;
forvec(v = vector(5, i, [0, p - 1]), \
  if (v != vector(5) && Mod(v[2]^2 + v[3]^2 - 2*v[1]^2, p) == 0 && Mod(v[4]^2 + v[5]^2 - 2*v[1]^2, p) == 0, n++));
print("#X(F_7) = ", n / (p - 1));
quit
