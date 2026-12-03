# The referee's omitted conics on 7b (PART2 correction 2): relation curves B = [1 +- i]A or
# A = [1 +- i]B through (O,O), whose lift to the fixed-class cover W is ramified but whose
# quotient by the deck involution sigma has genus 1. Quotient model as in relation_curves.sage:
#     t^2 = u (u^2 - 1) * h(X_A, X_B),   X = x(2Q') written in u = x(Q'),  h = 2 X_A - X_B - 1.
K.<i> = QuadraticField(-1)
R.<u> = K[]
F = R.fraction_field()
phi = (u^2 + 1)^2 / (4*u*(u^2 - 1))
def mul1pi(X, s):                 # x([1 + s i]P) from x(P)
    return -s*i*(X^2 - 1)/(2*X)
def odd(f):
    f = F(f); n, d = f.numerator(), f.denominator()
    c = sum(g.degree() for g, e in n.factor() if e % 2) + sum(g.degree() for g, e in d.factor() if e % 2)
    return c + ((n.degree() - d.degree()) % 2)
for s in (1, -1):
    for swap in (False, True):
        XA, XB = (phi, mul1pi(phi, s)) if not swap else (mul1pi(phi, s), phi)
        h = 2*XA - XB - 1
        r = odd(u*(u^2 - 1)*h)
        # plane conic: X_A = m/D, X_B = (m+S)/D
        Rm.<m, S, D> = K[]
        XAp, XBp = m, m + S
        eq = (2*XBp*XAp + s*i*(XAp^2 - D^2)) if not swap else (2*XAp*XBp + s*i*(XBp^2 - D^2))
        print(("B = [1+%si]A" % ("" if s == 1 else "-")) if not swap else ("A = [1+%si]B" % ("" if s == 1 else "-")),
              ": genus of the sigma-quotient", (r - 2)//2, "| plane conic", eq, "= 0")
