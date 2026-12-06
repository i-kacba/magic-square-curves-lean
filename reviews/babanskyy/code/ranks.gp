\\ Rank spot-checks for side claims of aiXiv:2610.00154 (ellrank: [lower, upper, ...])
A=841^2; B=1681^2; L=A*B;
e1=ellinit([0,-(A+B+L),0,A*B+A*L+B*L,-A*B*L]);  \\ v^2=(u-A)(u-B)(u-L), fibre x0=841
print("fibre 841 quotient E_-: ellrank ", ellrank(e1)[1..2], "  torsion ", elltors(e1)[1..2]);
e2=ellinit([0,-(529+4225),0,529*4225,0]);       \\ y^2=x(x-529)(x-4225), Bremner shadow
print("Bremner shadow quotient: ellrank ", ellrank(e2)[1..2], " torsion ", elltors(e2)[1..2], " conductor ", ellglobalred(e2)[1]);
e3=ellinit([0,-(111+93750),0,111*93750,0]);     \\ y^2=x(x-111)(x-93750), central balanced branch
print("balanced central quotient: ellrank ", ellrank(e3)[1..2], " torsion ", elltors(e3)[1..2]);
e4=ellinit([-840^2,0]);
print("E_840: ellrank ", ellrank(e4)[1..2], "; Q=(1960,78400) on curve ", ellisoncurve(e4,[1960,78400]), " R=(1176,28224) on curve ", ellisoncurve(e4,[1176,28224]));
print("  2Q = ", ellmul(e4,[1960,78400],2), "  2R = ", ellmul(e4,[1176,28224],2));
print("  Gram det of (Q,R) > 0: ", matdet(ellheightmatrix(e4,[[1960,78400],[1176,28224]])) > 0);
