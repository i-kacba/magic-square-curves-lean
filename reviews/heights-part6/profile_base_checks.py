#!/usr/bin/env python3
"""Reproduce the plane factor checks using the pinned effective-heights generator."""

import argparse
from pathlib import Path
from subprocess import run
import sys

import sympy as sp


def genus_132(factor, singular):
    # The diagonal is (P,-P,P). Its tangent in the first two
    # elliptic coordinates is u+v=0.
    u, v = sp.symbols("u v")
    p = -(u+3*v)/2
    tangent = sp.Poly(v**2*p**2-2*u**2*p**2+u**2*v**2, u, v)
    triple = tangent.exquo(sp.Poly(u+v, u, v)).as_expr()
    cubic = sp.Poly(triple.subs(v, 1), u)
    assert cubic.degree() == 3 and cubic.discriminant() != 0 and cubic.eval(-1) != 0
    assert sp.expand(u**2-2*v**2+p**2-(u+v)*(5*u+v)/4) == 0

    terms = [
        f"({coefficient})*m^{factor.total_degree()-i-j}*t^{j}"
        for (i, j), coefficient in factor.terms()
    ]
    code = "\n".join(
        [
            "ring Q=0,(h,m,t),dp;",
            "poly f0=m^3-m;",
            "poly F=" + "+".join(terms) + ";",
            "ideal I=9*((m-t)^3-(m-t))-4*f0,"
            "9*((m+t)^3-(m+t))-16*f0,h*t*f0-1,F;",
            'print("DIMENSION="+string(dim(std(I))));',
            "quit;",
        ]
    )
    result = run(
        [singular, "-q", "--no-rc"], input=code,
        capture_output=True, text=True, check=True,
    )
    if result.stderr or result.stdout.strip() != "DIMENSION=-1":
        raise ArithmeticError(result.stdout + result.stderr)

    relation_square_sum = 1**2+3**2+2**2
    arithmetic_genus = 4*relation_square_sum-5
    normalized_genus = arithmetic_genus-(relation_square_sum-3)-3
    # Six branches at two-pole nodes, three at the triple origin
    # and three at the finite order-two points of the diagonal.
    numerator = 2*normalized_genus-2-12
    assert numerator % 4 == 0
    return 1+numerator//4


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("effective", type=Path)
    parser.add_argument("--singular", default="Singular")
    parser.add_argument("--only-132-genus", action="store_true")
    args = parser.parse_args()
    sys.path.insert(0, str(args.effective.resolve()))
    from curves import boundary_factor, components, singular_check

    if not args.only_132_genus:
        for profile in ((1, 3, 2), (1, 3, 4), (3, 1, 4)):
            boundary = {str(f): k for f, k in components(profile) if boundary_factor(f)}
            assert boundary == {"s": 1, "d": 2}, boundary
            print(profile, "boundary factors", boundary, flush=True)
            factors = singular_check(args.singular, profile, 90, "abs")
            assert factors == [1], factors
            print(profile, "absolute components [1]", flush=True)
    profile = (1, 3, 2)
    factor, = [f for f, _ in components(profile) if not boundary_factor(f)]
    genus = genus_132(factor, args.singular)
    assert genus == 16
    print(profile, "empty gradient ideal, base genus", genus)
