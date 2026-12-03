\\ genus-1 lift of the line m - 2S + D = 0 on the 7h twist (1,3,2,6,3,6,1): b^2 = 6(e^2-a^2), c^2 = 4e^2-3a^2
u = (30/11 - 56*t/11)/(4*t^2-3);
x = 5/11 + u; y = 7/11 + t*u;
\\ keep the content: dividing by a content of non-square class would compute a quadratic twist
q = 6*(y^2 - x^2)*(11*(4*t^2-3))^2;
print("quartic: ", factor(q));
\\ Jacobian via Cremona's invariants of a quartic a t^4 + b t^3 + c t^2 + d t + e
a=polcoeff(q,4); b=polcoeff(q,3); c=polcoeff(q,2); d=polcoeff(q,1); e=polcoeff(q,0);
II = 12*a*e - 3*b*d + c^2; JJ = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*e*b^2 - 2*c^3;
E = ellinit([0,0,0,-27*II,-27*JJ]); E = ellinit(ellminimalmodel(E));
print("Jacobian: ", E[1..5], "  conductor ", ellglobalred(E)[1]);
print("ellrank: ", ellrank(E));
print("analytic rank: ", ellanalyticrank(E));
