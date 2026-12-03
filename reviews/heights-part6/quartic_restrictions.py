#!/usr/bin/env python3
"""Verify retained restrictions and detect list entries lying in the even families."""

import argparse
from functools import reduce
from itertools import product
import json
from pathlib import Path

import sympy as sp


R, T, Z, P = sp.symbols("r t z p")
CELLS = list(product((-1, 0, 1), repeat=2))


def entries(folder, name):
    return [json.loads(line) for line in (folder / name).read_text().splitlines()]


def parity(equation, i, j, field):
    section = sp.Poly(equation.subs(R, -i*T-j*Z).subs(Z, 1), T, domain=field)
    if section.is_zero:
        raise ArithmeticError("cell-line component")
    # The missing affine degree is the vanishing order at [T:Z]=[1:0].
    return section.degree() % 2 == 0 and all(
        mult % 2 == 0 for _, mult in section.sqf_list()[1]
    )


def symmetries(form):
    for swap, s, d in product((False, True), (-1, 1), (-1, 1)):
        change = {T: s*(Z if swap else T), Z: d*(T if swap else Z)}
        yield form.subs(change, simultaneous=True)


def family_matches(form, family):
    target = sp.Poly(form, R, T, Z)
    key, normalizer = target.terms()[0]
    for image in symmetries(family):
        coeff = sp.Poly(image, R, T, Z)
        pivot = coeff.coeff_monomial(key)
        conditions = [
            sp.Poly(normalizer*coeff.coeff_monomial(m)-pivot*target.coeff_monomial(m), P)
            for m in set(coeff.monoms()) | set(target.monoms())
        ]
        common = reduce(sp.Poly.gcd, conditions)
        if common.is_zero:
            raise ArithmeticError("constant family")
        # Delete roots at which the whole quartic vanishes.
        for factor, _ in common.factor_list()[1]:
            if not sp.Poly(pivot, P).rem(factor).is_zero:
                yield str(factor.monic().as_expr())
        top = sp.Poly(image, P).LC()
        if sp.Poly(top, R, T, Z).monic() == target.monic():
            yield "infinity"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exceptional", type=Path)
    args = parser.parse_args()
    pure = entries(args.exceptional, "quartic_linear_verify.out")
    assert len(pure) == 5
    for entry in pure:
        form = sp.sympify(entry["equation"])
        assert all(parity(form, i, j, sp.QQ) for i, j in CELLS)

    for omit, expected in ((0, 29), (1, 21), (4, 26)):
        retained = entries(args.exceptional, f"quartic_omit_checks_{omit}.out")
        forms = [sp.sympify(row["equation"]) for row in retained if "equation" in row]
        assert len(forms) == expected
        for form in forms:
            assert sum(parity(form, i, j, sp.QQ) for i, j in CELLS) >= 8
        families = [
            (row["mask"], sp.sympify(row["family"]))
            for row in entries(args.exceptional, f"quartic_reconstruct_{omit}.out")
            if "family" in row
        ]
        for _, family in families:
            assert all(
                parity(family, i, j, sp.QQ.frac_field(P))
                for k, (i, j) in enumerate(CELLS)
                if k != omit
            )
        print(f"omission {omit}: {len(forms)} tabulated forms, {len(families)} families")
        for index, form in enumerate(forms, 1):
            for mask, family in families:
                params = sorted(set(family_matches(form, family)))
                if params:
                    print(f"  row {index}, family {mask}, parameters {params}")
