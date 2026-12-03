\\ Bremner's square in the Kummer model of the six-square surface XIII
\\ (REPORT.md, Proposition 8).  Rows i = 0 and i = 1 are progressions with
\\ common difference D; the points R0 = (m, ...) and R1 = (m+S, ...) lie in
\\ 2 E_D(Q), E_D : y^2 = x^3 - D^2 x.
\\ Run:  gp -q bremner_kummer.gp
default(parisizemax, "1G");
m = 180625; S = -41496; D = 138600;
E = ellinit([0, 0, 0, -D^2, 0]);
R0 = [m, 425*205*565]; R1 = [m+S, 373*23*527];
if (!ellisoncurve(E, R0) || !ellisoncurve(E, R1), error("not on curve"));
r = ellrank(E);
print("rank bounds: ", r[1..2]);
G = ellsaturation(E, r[4], 100);
print("generators (saturated at p <= 100): ", G);
print("torsion: ", elltors(E)[2]);
if (!ellisdivisible(E, R0, 2, &Q0) || !ellisdivisible(E, R1, 2, &Q1), error("not halvable"));
print("Q0 = ", Q0, "   Q1 = ", Q1);
\\ express Q0, Q1 in the generators modulo torsion (exact check after rounding)
Hg = ellheightmatrix(E, G);
c0 = round(matsolve(Hg, vector(2, k, ellheight(E, G[k], Q0))~));
c1 = round(matsolve(Hg, vector(2, k, ellheight(E, G[k], Q1))~));
print("Q0 = ", c0, " . G mod torsion;   Q1 = ", c1, " . G mod torsion");
T = elltors(E)[3];
istors(P) = ellorder(E, P) > 0;
d0 = elladd(E, Q0, ellneg(E, elladd(E, ellmul(E, G[1], c0[1]), ellmul(E, G[2], c0[2]))));
d1 = elladd(E, Q1, ellneg(E, elladd(E, ellmul(E, G[1], c1[1]), ellmul(E, G[2], c1[2]))));
print("differences are torsion: ", istors(d0), " ", istors(d1), "   (", d0, ", ", d1, ")");
print("seventh cell 2x(2Q0) - x(2Q1) - D = ", 2*R0[1] - R1[1] - D, " = 289^2: ", 2*R0[1] - R1[1] - D == 289^2);
