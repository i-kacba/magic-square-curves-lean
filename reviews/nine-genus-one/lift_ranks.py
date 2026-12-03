"""Lift modular kernel bases and certify them over Z. Requires NumPy and python-flint.

The original solver supplies candidates. All characteristic-zero lower bounds
are tested separately by integer polynomial substitution in forms.py.
"""
import argparse
import json
import math
import sys
from functools import reduce

from flint import fmpz_mat
from forms import DATA, SOURCE, chart_orders, node_charts

sys.path.insert(0, str(DATA.parent / "scripts"))
from symdiff import PRIMES, modular_kernel, ratrec, rref_mod


def certify_node_dimensions(forms, m, char, wanted):
    jets = []
    for f in forms:
        terms = {}
        for point, base, numerator in node_charts(f,m,char):
            for (i,s,v), coeff in numerator.terms():
                if base+i < 1:
                    terms[(base+i,point,s,v)] = coeff
        jets.append(terms)
    keys = sorted(set.union(*(set(d) for d in jets)))
    for mu,dim in wanted.items():
        cols = [key for key in keys if key[0]<int(mu)]
        rank = fmpz_mat([[d.get(k,0) for k in cols] for d in jets]).rank() if cols else 0
        assert len(forms)-rank == dim, (m,char,mu,dim,rank)


def certify(m, n, row, filtration):
    char = set(map(tuple, row["T"]))
    size, expected = row["orbit_size"], row["orb"]
    modulus, acc = 1, None
    for prime in PRIMES[:5]:
        pr, basis = modular_kernel(m, n, sorted(char), prime)
        compact, pivots = rref_mod(basis.T, prime)
        assert len(pivots) == expected
        if acc is None:
            target = pivots
            acc = [[0]*pr.N0 for _ in pivots]
        assert pivots == target
        inv = pow(modulus, -1, prime)
        for rr, new in zip(acc, compact):
            for i, v in enumerate(new):
                rr[i] += modulus * ((int(v)-rr[i])*inv % prime)
        modulus *= prime
        forms = []
        for rr in acc:
            reconstructed = [ratrec(v, modulus) for v in rr]
            if any(v is None or (v.numerator - r*v.denominator) % modulus
                   for r, v in zip(rr, reconstructed)):
                break
            den = reduce(math.lcm, (v.denominator for v in reconstructed), 1)
            rep = SOURCE.from_dict({pr.xs[pr.ia[i]]+pr.ws[pr.ib[i]]: int(v*den)
                                    for i,v in enumerate(reconstructed) if v})
            if min(chart_orders(rep, m, char, nodes=False)[0]) < 0:
                break
            forms.append(rep)
        if len(forms) == expected:
            # The rational basis restricted to the pivot columns is the identity.
            if filtration:
                certify_node_dimensions(forms,m,char,row["mu"])
            print(f"orbit {row['orbit_index']:2} size {size}: exact dimension {expected},"
                  f" modulus {modulus}", flush=True)
            return size*expected
    raise ArithmeticError(f"unresolved orbit {row['orbit_index']}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("m", type=int, choices=(1, 2, 6, 8), help="tensor degree")
    ap.add_argument("--twist", type=int, choices=(3, 4, 5),
                    help="positive hyperplane twist for degrees one and two (default 5)")
    ap.add_argument("--orbit", type=int, help="check one orbit index")
    ap.add_argument("--filtration",action="store_true",help="also check all node-order dimensions over Q")
    args = ap.parse_args()
    m = args.m
    if args.twist is not None and m not in (1,2):
        ap.error("--twist applies only to degrees one and two")
    n = {1:5,2:5,6:0,8:-1}[m] if args.twist is None else args.twist
    rows = json.loads((DATA/f"scan_m{m}_n{n}_p524287.json").read_text())
    positive = [r for r in rows if r["orb"] and args.orbit in (None,r["orbit_index"])]
    assert positive
    total = sum(certify(m, n, r, args.filtration) for r in positive)
    if args.orbit is None:
        assert total == sum(r["orbit_size"]*r["orb"] for r in rows)
    print("characteristic-zero lower bound certified:", total)
    if args.filtration:
        for mu in positive[0]["mu"]:
            dimension = sum(r["orbit_size"]*r["mu"][mu] for r in positive)
            print(f"order at least {mu}: characteristic-zero dimension {dimension}")
