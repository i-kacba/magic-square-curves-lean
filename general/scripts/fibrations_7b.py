"""Trivial-class locus of the five K3 fibrations of 7b (general/PART2.md section 3, Proposition P).

For each degree-four seven-line K3 quotient of 7b (surfaces/quotients/sevenline_models.json), the
fibration is the pencil of lines through the triple point P1, with base conic w^2 = -u. The relation
{M, a1} has class g1(u) = l_M / l_a1 along the pencil. This prints the class of g1 on the base (modulo
squares in Q(w)) and checks that Bremner's fibre is a rational point of the trivial-class locus
{w^2 = -u, z^2 = g1}, which is therefore a conic with a rational point, i.e. P^1 over Q.
Run:  .venv/bin/python general/scripts/fibrations_7b.py      (exact; seconds)
"""
import json
import os

import sympy as sp

u, w = sp.symbols("u w")


def sqfree(q):
    q = sp.Rational(q)
    s = -1 if q < 0 else 1
    n = 1
    for p, e in sp.factorint(abs(q.p) * q.q).items():
        if e % 2:
            n *= p
    return s * n


def main():
    here = os.path.dirname(__file__)
    models = json.load(open(os.path.join(here, "..", "..", "surfaces", "quotients", "sevenline_models.json")))
    for m in models:
        g1 = sp.factor(sp.sympify(m["g1"]).subs(u, -w ** 2))
        num, den = sp.fraction(g1)
        cls = sp.factor(num * den)
        ub = sp.Rational(sp.sympify(m["bremner"][0]))
        w0 = sp.sqrt(-ub)
        assert w0.is_rational, "Bremner's fibre is not on the base conic"
        val = sp.sympify(m["g1"]).subs(u, ub)
        assert sqfree(val) == 1, "g1 is not a square on Bremner's fibre"
        print("case %d  M = %-6s  class of g1 on the base: %-22s  Bremner w0 = %s: rational point of z^2 = class"
              % (m["case"], m["M"], cls, w0))


if __name__ == "__main__":
    main()
