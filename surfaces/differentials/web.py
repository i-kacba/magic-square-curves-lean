"""The web of a trivial-character symmetric differential eta = N(x; x cross dx) / prod_{c in A} l_c^P, compared with
Carlson's web.

On the incidence {x . w = 0} (chart m = 1: x = (1, a, b), tangent line w = (u : -p : 1), b = p a - u) the web is
F_N(a, p, u) = N((1, a, pa - u); (u, -p, 1)) = 0.  Carlson's web is F = 2apu(p^2 - 1) + (u^2 - 1)(u^2 - 3p^2), and
Carlson's eta_4 = Ntilde'(x; w) / prod_{all nine} l_c with Ntilde' = (1/3) x . (grad A(w) x grad B(w)),
A = c1(c1^2 - c0^2), B = c2(c2^2 - c0^2).  The script decides whether F_N = g(a, b) * F with g depending on the point
only (then eta = (rational function) * eta_4 and the webs coincide), by exact division.
Usage: python3 -B web.py data/offnode_7a_m4.json
"""
import json
import sys

import sympy as sp

a, b, p, u = sp.symbols("a b p u")
x0, x1, x2, w0, w1, w2 = sp.symbols("x0 x1 x2 w0 w1 w2")
c0, c1, c2 = sp.symbols("c0 c1 c2")
F = 2 * a * p * u * (p**2 - 1) + (u**2 - 1) * (u**2 - 3 * p**2)


def ntilde_prime():
    A = c1 * (c1**2 - c0**2)
    B = c2 * (c2**2 - c0**2)
    gA = [sp.diff(A, v) for v in (c0, c1, c2)]
    gB = [sp.diff(B, v) for v in (c0, c1, c2)]
    cr = [gA[1] * gB[2] - gA[2] * gB[1], gA[2] * gB[0] - gA[0] * gB[2], gA[0] * gB[1] - gA[1] * gB[0]]
    e = sp.Rational(1, 3) * (x0 * cr[0] + x1 * cr[1] + x2 * cr[2])
    return sp.expand(e.subs({c0: w0, c1: w1, c2: w2}, simultaneous=True))


def on_incidence(N):
    return sp.expand(N.subs({x0: 1, x1: a, x2: p * a - u, w0: u, w1: -p, w2: 1}, simultaneous=True))


if __name__ == "__main__":
    # sanity: Carlson's F is the incidence form of 3 * Ntilde' up to sign (checked, not assumed)
    Fp = on_incidence(ntilde_prime())
    ratio_c = sp.cancel(Fp / F)
    print("Ntilde' on the incidence / F =", ratio_c)
    data = json.load(open(sys.argv[1]))
    for i, sol in enumerate(data["solutions"]):
        N = sp.sympify(sol["N"])
        FN = on_incidence(N)
        q = sp.cancel(FN / F)
        g = sp.factor(sp.cancel(q.subs(u, p * a - b)))
        same = not g.has(p)
        print(f"{data['config']} solution {i}: web equals Carlson's web: {same}" + (f"; eta = g * eta_4-type, g(a,b) = {g}" if same else ""))
        if not same:
            print("   F_N =", sp.factor(FN))


def integral_lines(Ns):
    """Lines that are integral curves of the web of every N in Ns: b = p0 a - u0 (F_N(a, p0, u0) = 0 for all a),
    vertical lines a = a0, and the line at infinity m = 0."""
    p0, u0, a0, db = sp.symbols("p0 u0 a0 db")
    eqs = []
    for N in Ns:
        FN = on_incidence(N).subs({p: p0, u: u0}, simultaneous=True)
        eqs += sp.Poly(sp.expand(FN), a).coeffs()
    G = sp.groebner(eqs, p0, u0, order="lex")
    sols = sp.solve(list(G.exprs), [p0, u0], dict=True)
    vert = []
    for N in Ns:
        Nv = sp.expand(N.subs({x0: 1, x1: a0, x2: b, w0: a0 * db, w1: -db, w2: 0}, simultaneous=True))
        vert.append(sp.factor(sp.Poly(Nv, b, db).as_expr()))
    # vertical line a = a0: integral iff N vanishes identically in b there
    vsol = None
    for N in Ns:
        Nv = sp.Poly(sp.expand(N.subs({x0: 1, x1: a0, x2: b, w0: a0 * db, w1: -db, w2: 0}, simultaneous=True)), b, db)
        cs = Nv.coeffs()
        g = sp.gcd_list(cs) if cs else 0
        roots = set(sp.roots(sp.Poly(g, a0)).keys()) if g != 0 and sp.Poly(g, a0).degree() > 0 else set()
        vsol = roots if vsol is None else vsol & roots
    S_, D_, dS_, dD_ = sp.symbols("S_ D_ dS_ dD_")
    infinity = all(sp.expand(N.subs({x0: 0, x1: S_, x2: D_, w0: S_ * dD_ - D_ * dS_, w1: 0, w2: 0}, simultaneous=True)) == 0 for N in Ns)
    return sols, sorted(vsol, key=str), infinity


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[2] == "lines":
    data = json.load(open(sys.argv[1]))
    Ns = [sp.sympify(s["N"]) for s in data["solutions"]]
    sols, vert, inf = integral_lines(Ns)
    print(f"{data['config']}: integral lines b = p0 a - u0 (common to the whole space): {sols}")
    print(f"   vertical lines a = a0: {vert};  line at infinity m = 0 integral: {inf}")


def is_integral(N, xpar, t):
    """Is the parametrised plane curve x(t) an integral curve of the web N = 0?"""
    dx = [sp.diff(e, t) for e in xpar]
    w = [xpar[1] * dx[2] - xpar[2] * dx[1], xpar[2] * dx[0] - xpar[0] * dx[2], xpar[0] * dx[1] - xpar[1] * dx[0]]
    return sp.expand(N.subs({x0: xpar[0], x1: xpar[1], x2: xpar[2], w0: w[0], w1: w[1], w2: w[2]}, simultaneous=True)) == 0


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[2] == "conics":
    t = sp.symbols("t")
    gp = (2 * (t**2 - t + 1), 2 * t**2 - 2 * t - 1, t**2 - 4 * t + 1)
    gm = (2 * (t**2 + t + 1), 2 * t**2 + 2 * t - 1, -(t**2 + 4 * t + 1))
    data = json.load(open(sys.argv[1]))
    for i, s_ in enumerate(data["solutions"]):
        N = sp.sympify(s_["N"])
        print(f"{data['config']} solution {i}: Gamma_+ integral: {is_integral(N, gp, t)}, Gamma_- integral: {is_integral(N, gm, t)}")
