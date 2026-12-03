\\ Rationalize c^2 = 4e^2 - 3a^2 with the point (a,e,c) = (5,7,11).
\\ The equation for b then has quartic model z^2 = Q.
u = (30-56*t)/(11*(4*t^2-3));
x = 5/11+u;
y = 7/11+t*u;
if (4*y^2-3*x^2!=1, error("Invalid conic parametrization"));
Q = 6*(y^2-x^2)*(11*(4*t^2-3))^2;
if (Q!=24*(t+3)*(3*t-2)*(4*t+1)*(8*t-9), error("Unexpected quartic"));
a = polcoef(Q,4); b = polcoef(Q,3); c = polcoef(Q,2);
d = polcoef(Q,1); e = polcoef(Q,0);
II = 12*a*e - 3*b*d + c^2;
JJ = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*e*b^2 - 2*c^3;
E = ellminimalmodel(ellinit([0,0,0,-27*II,-27*JJ]));
if (E[1..5]!=[0,0,0,-156,560], error("Unexpected minimal model"));
P = [-8,36];
if (!ellisoncurve(E,P) || ellmul(E,P,2)[1]!=65/4, error("Invalid point witness"));
print("minimal equation ", E[1..5], ", conductor ",ellglobalred(E)[1]);
print("point ", P, ", double ", ellmul(E,P,2));
rank = ellrank(E);
if (rank[1..2]!=[1,1], error("Rank bounds did not agree"));
print("rank bounds and generators ",rank);
quit;
