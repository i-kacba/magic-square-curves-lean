"""Exact independent FLINT elimination and dual-leaf certificates."""

import json
import sys
from itertools import combinations, product
from math import gcd
from pathlib import Path

from flint import fmpz_mpoly_ctx, nmod_mpoly_ctx

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "nine/genus-one/data"
sys.path.insert(0, str(ROOT / "reviews/nine-genus-one"))
from forms import chart_orders, polynomial, cross, SOURCE

Z = fmpz_mpoly_ctx.get(("a", "p", "u"))
a, p, u = Z.gens()
b = a*p-u
axis = (1-a*a)*(1-b*b)
diagonal_plus = 1-(a+b)**2
diagonal_minus = 1-(a-b)**2
NODES = [(0,1,0), (0,0,1), (0,1,-1), (0,1,1),
         (1,1,0), (1,-1,0), (1,0,1), (1,0,-1)]


def tangent(f):
    return f.compose(Z.constant(1), a, b, u, -p, Z.constant(1), ctx=Z)


def divide(f, g):
    q, remainder = divmod(f, g)
    assert not remainder
    return q


def orders(name, f, character, expected):
    lines, nodes = chart_orders(f, 4, character)
    assert min(lines) >= 0
    assert [nodes.get(P, nodes.get(tuple(-i for i in P))) for P in NODES] == expected
    print(name, "orders", expected, flush=True)


def forms_and_pairs():
    explicit = json.loads((DATA / "explicit_forms.json").read_text())
    quartics = {x["name"]: x for x in json.loads((DATA / "h4_forms.json").read_text())}
    gamma = next(x for x in json.loads((DATA / "more_forms.json").read_text())
                 if x["m"] == 4 and x["T"] == [[-1,-1], [1,1]])
    tau = polynomial(explicit["tau_P9"])
    beta = polynomial(quartics["beta_1"]["numerator"])
    omicron = polynomial(quartics["omicron_12"]["numerator"])
    gamma = polynomial(gamma["numerator"])
    orders("tau", tau, {(0,0)}, [-1,-1,-1,-1,-2,-2,-2,-2])
    orders("beta1", beta, set(), [-2,-2,2,0,-2,-2,-2,-2])
    orders("omicron12", omicron, set(), [0,0,-2,-2,2,2,-2,-2])
    orders("gamma1", gamma, {(-1,-1),(1,1)}, [0,0,0,-2,-1,-1,-1,-1])
    x,y,z,U,V,W = SOURCE.gens()
    incidence = x*U+y*V+z*W
    for changed in [tau.compose(x,-y,z,U,-V,W), tau.compose(x,z,y,U,W,V)]:
        assert not (changed-tau) % incidence or not (changed+tau) % incidence
    G = divide(tangent(tau), axis)
    B = tangent(beta)
    O = divide(tangent(omicron), axis)
    C = divide(tangent(gamma), axis)
    F4 = u**4-a*a*p**4-b*b-3*(a*a+b*b)*p*p+4*a*b*p*(p*p+1)+3*p*p
    # Carlson's quartic numerator in the tangent-line chart.
    assert F4 == 2*a*p*u*(p*p-1)+(u*u-1)*(u*u-3*p*p)
    assert [f.degrees()[0] for f in (G,B,O,C)] == [5,10,6,4]

    def X(f):
        return G.derivative("a")*(f.derivative("p")+a*f.derivative("u")) - (
                G.derivative("p")+a*G.derivative("u"))*f.derivative("a")

    bigden = F4*diagonal_plus*diagonal_minus
    H = 2*bigden*X(C) - C*(2*diagonal_plus*diagonal_minus*X(F4)
                            +F4*diagonal_minus*X(diagonal_plus)
                            +2*F4*diagonal_plus*X(diagonal_minus))
    return {
        "tau-beta1": (G,B,(107,15,[40]),(G,B)),
        "tau-omicron12": (G,O,(70,15,[4,8]),(G,O)),
        "beta1-beta2": (B,B.compose(-a,-p,u),(168,19,[40]),(B,B.compose(-a,-p,u))),
        "tau-gamma1": (G,C,(55,15,[16]),(G,C)),
        "tau-ratio": (G,H,(178,16,[2,50]),(G,)),
    }


def remove_arrangement_pencils(f):
    """Strip known pencils to keep exact factorization small."""
    cells = [(1,i,j) for i,j in product((-1,0,1), repeat=2)]
    seen = set()
    for L, M in combinations(cells, 2):
        P = cross(L, M)
        scale = gcd(*P)
        P = tuple(c // scale for c in P)
        if next(c for c in P if c) < 0:
            P = tuple(-c for c in P)
        seen.add(P)
    factors = []
    for x,y,z in sorted(seen):
        lin = x*u-y*p+z
        if lin.total_degree() == 0:
            continue
        exponent = 0
        while True:
            q, r = divmod(f,lin)
            if r:
                break
            f = q
            exponent += 1
        if exponent:
            factors.append((lin, exponent))
    return f, factors


def test_nonleaf(f, r):
    # r is primitive over Z. If it divided the cleared Horner expression
    # over Q, Gauss's lemma would give divisibility modulo every prime
    # where r remains nonconstant.
    for prime in (1009, 65521):
        M = nmod_mpoly_ctx.get(("a","p","u"), prime)
        R = M.from_dict(r.to_dict())
        if R.total_degree() <= 0 or r.derivative("u") == 0:
            continue
        rp, ru = R.derivative("p"), R.derivative("u")
        n = f.degrees()[0]
        coeffs = [{} for _ in range(n+1)]
        for (i,j,k), c in f.to_dict().items():
            coeffs[i][0,j,k] = c
        out, q = M.constant(0), M.constant(1)
        for i in range(n,-1,-1):
            out = (-rp*out + q*M.from_dict(coeffs[i])) % R
            q = (q*ru) % R
        if out:
            return prime
    raise AssertionError("Could not certify failure of leaf test")


def main():
    pairs = forms_and_pairs()
    for name in sys.argv[1:] or pairs:
        f, g, expected, tests = pairs[name]
        print("Eliminating", name, flush=True)
        R = f.resultant(g, "a")
        assert R and R.degrees()[0] == 0
        residual, linear = remove_arrangement_pencils(R)
        unit, remainder = residual.factor()
        factors = linear + remainder
        nonlinear = [(r, e) for r,e in factors if r.total_degree() > 1]
        actual = R.total_degree(), len(factors)-len(nonlinear), sorted(r.total_degree() for r,e in nonlinear)
        print(name, actual, "linear degrees with multiplicities",
              [(str(r), e) for r,e in factors if r.total_degree() == 1], flush=True)
        assert actual == expected
        for r,e in nonlinear:
            primes = [test_nonleaf(f,r) for f in tests]
            print("  degree",r.total_degree(),"multiplicity",e,"nonzero remainders modulo",primes,flush=True)


if __name__ == "__main__":
    main()
