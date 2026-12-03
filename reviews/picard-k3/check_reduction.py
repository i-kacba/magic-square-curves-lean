"""Recount the certificate primes and reconstruct Frobenius exactly (Sage Python)."""
from functools import lru_cache
from itertools import combinations, product
from json import loads
from math import lcm
from pathlib import Path

import numpy as np
from sage.all import GF, QQ, ZZ, PolynomialRing, kronecker_symbol

DIR = Path("surfaces/picard")
R = PolynomialRing(QQ, "x")
x = R.gen()
GRID = list(product((-1, 0, 1), repeat=2))
CASES = {
    "6a": ("IV", 20, None), "6b": ("XI", 19, (5, 7)),
    "6c": ("VI", 20, None), "6d": ("XIII", 20, None),
    "6e": ("XV", 18, (5,)), "6f": ("X", 19, (5, 7)),
    "6g": ("VIII", 18, (11,)), "6h": ("VII", 19, (5, 11)),
    "6i": ("XIV", 19, (5, 11)), "6j": ("XII", 19, (5, 7)),
    "6k": ("II", 20, None), "6l": ("XVI", 19, (5, 11)),
    "6m": ("I", 19, (5, 7)), "6n": ("IX", 18, (7,)),
    "6o": ("V", 20, None), "6p": ("III", 20, None),
}
DISC = {"6a": -2, "6c": -2, "6d": -1, "6k": -1, "6o": -6, "6p": -3}


@lru_cache(None)
def character_table(p, k):
    """Translations of the square character in additive polynomial coordinates."""
    F = GF(p**k, "a")
    basis = [F.gen()**j for j in range(k)]
    coords = list(product(range(p), repeat=k))
    square = {a*a for a in F}
    chi = np.empty((p,)*k, dtype=np.int8)
    for digits in coords:
        a = sum((d*b for d, b in zip(digits, basis)), F.zero())
        chi[digits] = 0 if a == 0 else (1 if a in square else -1)
    axes = tuple(range(k))
    translate = np.array([np.roll(chi, tuple(-d for d in digits), axis=axes).ravel()
                          for digits in coords])
    positions = {a: index for index, a in enumerate(coords)}
    indices = [
        [positions[tuple((i*d + (j if n == 0 else 0)) % p for n, d in enumerate(s))]
         for s in coords]
        for i, j in GRID
    ]
    infinity = [translate[positions[(i % p,) + (0,)*(k-1)]] for i, _ in GRID]
    return translate, indices, infinity


def count(cells, p, k):
    # Charts (m:S:1), (m:1:0), (1:0:0).
    table, idx, infinity = character_table(p, k)
    affine = np.ones(table.shape, dtype=np.int8)
    boundary = np.ones(table.shape[1], dtype=np.int8)
    for i in cells:
        affine *= table[idx[i]]
        boundary *= infinity[i]
    return int(affine.sum()) + int(boundary.sum()) + 1


def power_sums(P, k):
    d = P.degree()
    co = list(reversed(P.list()))
    sums = [d]
    for j in range(1, k+1):
        s = -sum(co[a]*sums[j-a] for a in range(1, min(j-1, d)+1))
        if j <= d:
            s -= j*co[j]
        sums.append(s)
    return sums[1:]


def reconstruct(traces, p, d):
    m = d//2
    coeffs = [QQ.one()]
    for k in range(1, m+1):
        coeffs.append(-sum(coeffs[k-i]*traces[i-1] for i in range(1, k+1))/k)
    out = []
    for sign in (-1, 1):
        if d % 2 == 0 and sign == -1 and coeffs[m]:
            continue
        co = coeffs + [sign * p**(2*j-d) * coeffs[d-j] for j in range(m+1, d+1)]
        assert all(c in ZZ for c in co)
        P = R(co[::-1])
        if power_sums(P, len(traces)) == traces:
            out.append(P)
    return out


def reduction(P, p, fixed):
    n, rank = 1, fixed
    non_tate = R.one()
    for factor, e in (P(p*x)/p**P.degree()).factor():
        order = factor.is_cyclotomic(certificate=True)
        if order:
            n = lcm(n, int(order))
            rank += e*factor.degree()
        else:
            non_tate *= factor**e
    if rank != 20:
        return rank, None
    assert non_tate.degree() == 2
    Q = R(p**2 * non_tate(x/p))
    t = power_sums(Q, n)[-1]
    return rank, (n, t, -ZZ(2*p**n-t).squarefree_part())


def main():
    source = loads((DIR/"split_curves.json").read_text())
    stored = loads((DIR/"charpolys.json").read_text())
    traces_stored = loads((DIR/"frobenius_traces.json").read_text())
    for name, (roman, rho, primes) in CASES.items():
        cells = source[roman]["cells"]
        dets = [(j-i)*(w-u)-(k-i)*(v-u)
                for (i,u),(j,v),(k,w) in combinations([GRID[b] for b in cells], 3)]
        n3 = dets.count(0)
        if primes is None:
            primes = (min(int(p) for p, rows in stored[roman]["primes"].items()
                          if len(rows) == 1 and rows[0].get("artin_tate", {}).get("disc_class") == DISC[name]),)
        reductions = []
        for p in primes:
            assert p >= 5 and all(v % p or v == 0 for v in dets)
            d = 6-n3
            k = d//2
            traces = [count(cells, p, a) for a in range(1, k+1)]
            candidates = reconstruct(traces, p, d)
            while len(candidates) != 1 and k < 4:
                k += 1
                traces.append(count(cells, p, k))
                candidates = reconstruct(traces, p, d)
            assert len(candidates) == 1, (name, p, traces, candidates)
            for a, value in enumerate(traces, 1):
                if f"{p}^{a}" in traces_stored:
                    assert traces_stored[f"{p}^{a}"][roman] == value
            P = candidates[0]
            record, = stored[roman]["primes"][str(p)]
            assert P == R(record["charpoly"])
            rank, spec = reduction(P, p, 16+n3)
            if spec:
                n, t, dclass = spec
                assert (n, t, dclass) == tuple(record["artin_tate"][k] for k in ("n", "t_n", "disc_class"))
            reductions.append((rank, spec))
            print(name, p, traces, P.factor(), rank, spec, flush=True)
        if rho == 20:
            assert reductions[0][1][-1] == DISC[name]
        elif rho == 19:
            assert all(rank == 20 for rank, _ in reductions)
            assert reductions[0][1][-1] != reductions[1][1][-1]
        else:
            assert reductions[0][0] == 18

    lattice = loads((DIR/"split_lattice.json").read_text())
    checked = 0
    for roman, record in lattice.items():
        basis = record.get("basis", [])
        if not basis:
            continue
        for p, rows in stored[roman]["primes"].items():
            if len(rows) != 1:
                continue
            p = ZZ(p)
            polynomial = R(rows[0]["charpoly"])
            for index in basis:
                sign = kronecker_symbol(ZZ(record["sqrt_fields"][index]), p)
                assert sign in (-1, 1)
                polynomial, remainder = polynomial.quo_rem(x-sign*p)
                assert not remainder, (roman, p, index)
            checked += 1
    print("Galois signs checked on stored polynomials", checked)
    assert checked == 190

    for name in ("6m", "6f", "6h", "6l"):
        roman = CASES[name][0]
        trace = count(source[roman]["cells"], 101, 1)
        assert trace == traces_stored["101^1"][roman]
        print(name, "counterexample trace at 101", trace)


if __name__ == "__main__":
    main()
