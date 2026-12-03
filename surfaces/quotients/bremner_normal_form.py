"""Bremner's point on the normal-form fibration of 7b (case 1; PART2.md, section 3.4):
its point R0 on the fibre E_{p0}, p0 = 289/205, is independent of the section
R1(p0) (non-zero height determinant; PARI), so it lies on no section q_n of the
family (2n+1)R1.  Run: python bremner_normal_form.py
"""
import cypari2
from fractions import Fraction as Fr
pari = cypari2.Pari()
p0 = Fr(289, 205); T0 = Fr(373, 527) ** 2
a, b, c, d = p0**2, 1 - p0**2, 2*(p0**2 - 1), 3 - 2*p0**2
A2, A4 = b*c + a*d, b*c*a*d
E = pari.ellinit([0, str(A2), 0, str(A4), 0])
x0 = a*c*T0
y0sq = x0**3 + A2*x0**2 + A4*x0
from math import isqrt
assert isqrt(y0sq.numerator)**2 == y0sq.numerator and isqrt(y0sq.denominator)**2 == y0sq.denominator
y0 = Fr(isqrt(y0sq.numerator), isqrt(y0sq.denominator))
R0 = [str(x0), str(y0)]
R1 = [str(a*c), str(a*c)]
print('on curve:', pari.ellisoncurve(E, R0), pari.ellisoncurve(E, R1))
print('rank bounds:', pari.ellrank(E)[:2])
H = pari.ellheightmatrix(E, [R0, R1])
print('height matrix:', H, ' det:', pari.matdet(H))
